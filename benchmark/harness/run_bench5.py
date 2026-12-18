"""Run BENCHMARK 5 with headless Claude Code (compute node only: bwrap fails on the interactive node).

    python harness/run_bench5.py --cond opus_v25 --model claude-opus-5-5 --arm v25 [--ids XCA06,...] [--split test]
                                [--jobs 3] [--timeout-min 120]

Same harness as harness/run_claude.py (tools, limits, isolation, background tasks off, shell timeouts), with these
differences:
  - tasks and prompts come from tasks/coverage_94/tasks.jsonl and tasks/coverage_94/prompts/<id>.md; the task's input files
    (tasks/coverage_94/inputs/<id>/, which may hold a complete MF6 model in model/) are copied into the workspace as inputs/;
  - runs live under /opt/agentflopy/bench5_runs/<cond>/<id> (+ _meta/); the sandbox hides
    every runs root except the task's own workspace (run_claude.ALL_RUNS);
  - ONE QUESTION ROUND. The prompt header tells every solver, on every task, that it may write questions to
    questions.json and stop once. If a session ends with questions.json and without answer.json, the harness
    answers from the task's key entry (`clarifications`: a question matches an item when it holds one keyword of
    every keyword group; anything else gets FALLBACK), resumes the same session with the answers, and keeps both
    rounds: _meta/.../result_round1.json, questions.json (questions, answers, which matched) and result.json (the
    final round, with the cost and turns of both rounds added);
  - for arms with the finish gate (a Stop hook), the hook lets the session stop when questions.json exists and
    answer.json does not, so the gate does not fight the question round;
  - MF6 binary outputs are deleted after each finished task (project quota).
harness/run_claude.py is not modified: this script re-points its module globals in THIS process only.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import threading
import time
import types
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths as P  # noqa: E402
import grade as G  # noqa: E402
import strip_outputs as SO  # noqa: E402
import verify_ablation as VA  # noqa: E402
import run_claude as RC  # noqa: E402

RUNS5 = RC.B / "bench5_runs"
SRC = P.set_dir("bench5")     # folder of the task set being run (tasks.jsonl, prompts/, inputs/, key/)


def set_bench(name: str) -> None:
    """Run another task set under the benchmark-5 harness and header (option B of 2026-10-08: the 84 older held-out
    tasks, `expert` and `bench4`, are rerun under the new header so that all 164 held-out tasks share one set of
    conditions). Runs go to <name>_runs; use condition names ending in _nh there (new header)."""
    global SRC, RUNS5, _KEY
    SRC = P.set_dir(name)
    RUNS5 = RC.B / f"{name}_runs"
    _KEY = None


FALLBACK = "No further information is available; use your judgement."
COMMON5 = """You are working on a groundwater modelling request (below). Work autonomously. Make, and state, reasonable
assumptions where the request leaves something open. If the request lacks a value that you cannot reasonably
assume and that changes the answer, you may write your questions (a JSON list of strings) to questions.json in the
working directory and end your reply without writing answer.json. You will then receive the answers in one
further message and continue. You get this one round only.
Solve every model to convergence: the values you report must not depend on the solver's closure settings or on
the starting guess.
This is a non-interactive session: it ends as soon as you reply without calling a tool, and apart from that one
question round nothing will wake you up later. Run every command in the foreground and wait for it, and do not
finish before answer.json is written. Shell commands time out after 10 minutes unless you set the Bash timeout
parameter (up to 2 hours) for long model runs.

Environment:
- Working directory: {ws}. Put all your scripts, model files and runs there.
- Python with flopy 3.11 (numpy, scipy, pandas, matplotlib, shapely, modflowapi): {py}
  (always set PYTHONNOUSERSITE=1). Do not install packages.
- MODFLOW 6.8.1: {mf6} (its shared library for the API: {env_bin}/libmf6.so); also gridgen and triangle
  in {env_bin}.
- No internet access: do not download anything. Use only local files, the installed packages and the local
  MODFLOW 6 distribution (documentation, input definitions and source) at {mf6doc}.
"""
INPUTS_NOTE = ("\nThe input files named in the request are in {ws}/inputs/ (copies of the originals; write your own "
               "files elsewhere in the workspace).\n")
BINARIES = (".hds", ".cbc", ".ucn", ".bud", ".trk", ".bin")
_tls = threading.local()
_KEY = None


def prompt(arm: str, tid: str, ws: Path) -> str:
    head = COMMON5.format(ws=ws, py=RC.PY, mf6=RC.MF6, env_bin=RC.ENV_BIN, mf6doc=RC.MF6DOC)
    if arm in RC.AGENT_ARMS:
        head += RC.AGENT.format(repo=RC.REPO)
    src = SRC / "inputs" / tid
    if src.is_dir() and any(src.iterdir()):
        head += INPUTS_NOTE.format(ws=ws)
    return head + "\n---\nRequest:\n\n" + (SRC / "prompts" / f"{tid}.md").read_text()


def gate_settings() -> dict:
    """The toolkit's finish gate as a Stop hook, skipped while a question round is pending."""
    ws = _tls.ws
    gate = f"PYTHONNOUSERSITE=1 {RC.PY} {RC.REPO}/skills_v2/tools/finish_gate.py --hook --max-blocks 2"
    cmd = f'if [ -f "{ws}/questions.json" ] && [ ! -f "{ws}/answer.json" ]; then exit 0; fi; {gate}'
    return {"hooks": {"Stop": [{"hooks": [{"type": "command", "command": cmd, "timeout": 900}]}]}}


def _run_with_inputs(argv, *args, **kw):
    """subprocess.run for run_claude.run_one: copy the task's inputs into the fresh workspace, then run."""
    if argv and argv[0] == "bwrap" and "--chdir" in argv:
        ws = Path(argv[argv.index("--chdir") + 1])
        src = SRC / "inputs" / ws.name
        if src.is_dir() and not (ws / "inputs").exists():
            shutil.copytree(src, ws / "inputs")
    return subprocess.run(argv, *args, **kw)


def strip_binaries(ws: Path) -> None:
    for f in ws.rglob("*"):
        if f.is_file() and f.suffix.lower() in BINARIES and "inputs" not in f.relative_to(ws).parts[:1]:
            f.unlink(missing_ok=True)


def compress_listings(ws: Path, min_bytes: float = 100e6) -> None:
    """After a run: gzip model listing files above 100 MB (content kept; mfsim.lst, which the grader reads, and the
    inputs are left alone). 2026-11-12: the published Big Sioux model writes a 767 MB listing per run, 67 GB after 21
    runs of the harder pilot, and the free-space guard stopped new tasks."""
    import gzip
    for f in ws.rglob("*"):
        try:
            if (f.is_file() and not f.is_symlink() and f.suffix.lower() in (".lst", ".list") and f.name != "mfsim.lst"
                    and f.relative_to(ws).parts[:1] != ("inputs",) and f.stat().st_size > min_bytes):
                with open(f, "rb") as src, gzip.open(str(f) + ".gz", "wb", compresslevel=3) as dst:
                    shutil.copyfileobj(src, dst, 1 << 22)
                f.unlink()
        except OSError:
            continue


MATCHING = "judge"             # or "keywords": set by --question-matching (owner's decision 2026-10-08: judge)
# Judge check of 2026-10-08 (harness/judge_check.py, 96 right + 96 unrelated wordings from builders and reviewers):
#   claude-haiku-5-5  alone: 83/96 right matched, 7-9/96 unrelated matched
#   claude-sonnet-5-5 alone: 94/96 right matched, 0/96 unrelated matched
#   keyword lists     alone: 93-94/96 right (in-sample: the lists were tuned on these wordings), 2-5/96 unrelated
#   Sonnet judge OR keywords: 96/96 right, 5/96 unrelated
# A missed right question makes a solver fail through no fault of its own, so a question counts as matched when
# the judge OR the keywords say so; both results are logged, and matches by keywords alone are audited after the runs.
JUDGE_MODEL = os.environ.get("BENCH5_JUDGE_MODEL", "claude-sonnet-5-5")
JUDGE_PROMPT = """A groundwater modeller is working on a client's request and may ask the client questions.
One piece of information is missing from the request:

{about}

The modeller asks the client:

{question}

Would a helpful client, answering this question, give that piece of information? Answer YES if the question asks
for it directly, asks for it in other words (plain or technical), or is a wider question that clearly includes it.
Answer NO if the question is about something else.
Reply with exactly one word: YES or NO."""


def judge_asks(about: str, question: str) -> bool | None:
    """A small model, called OUTSIDE the sandbox, decides whether the question asks for the missing value.
    Returns None when the call fails (the caller then falls back to the keyword result).
    BENCH5_JUDGE_MOCK=yes|no replaces the call (for testing the plumbing without a model)."""
    mock = os.environ.get("BENCH5_JUDGE_MOCK")
    if mock:
        return mock.lower().startswith("y")
    try:
        r = subprocess.run([str(RC.CLAUDE), "-p", "--model", JUDGE_MODEL, "--output-format", "json",
                            "--disallowedTools", "Bash", "Read", "Write", "Edit", "WebSearch", "WebFetch"],
                           input=JUDGE_PROMPT.format(about=about, question=question), capture_output=True, text=True,
                           timeout=180, cwd="/tmp")
        word = str(json.loads(r.stdout).get("result", "")).strip().upper()
    except (subprocess.TimeoutExpired, json.JSONDecodeError, OSError):
        return None
    return True if word.startswith("YES") else False if word.startswith("NO") else None


def answer_questions(tid: str, questions: list) -> tuple[list, list, list]:
    """Answers from the key entry's `clarifications`; FALLBACK for a question that matches no item.

    Returns (answers, matched, how). With MATCHING == "keywords" a question matches an item when it holds one
    keyword of every keyword group. With "judge" a small model decides (judge_asks); the keyword result is kept in
    `how` next to the judge's, and is used when the judge call fails. Both results are logged for the audit."""
    global _KEY
    if _KEY is None:
        _KEY = json.loads((SRC / "key" / "answers.json").read_text())
    items = (_KEY.get(tid) or {}).get("clarifications") or []
    answers, matched, how = [], [], []
    for q in questions:
        hit, note = None, {"keywords": False, "judge": None}
        for it in items:
            kw = G._matches(str(q), it["keywords"])
            jd = judge_asks(it["about"] + " (" + it["answer"] + ")", str(q)) if MATCHING == "judge" else None
            note = {"keywords": kw, "judge": jd}
            if jd is True or kw:
                hit = it
                break
        answers.append(hit["answer"] if hit else FALLBACK)
        matched.append(hit["about"] if hit else None)
        how.append(note)
    return answers, matched, how


def read_questions(f: Path) -> list:
    try:
        q = json.loads(f.read_text())
    except (json.JSONDecodeError, UnicodeDecodeError):
        q = [line.strip() for line in f.read_text(errors="replace").splitlines() if line.strip()]
    if isinstance(q, dict):
        q = q.get("questions") or list(q.values())
    return [str(x) for x in (q if isinstance(q, list) else [q])][:10]


def question_round(cond: str, arm: str, model: str, tid: str, timeout_min: float, dt1: float) -> str:
    ws, meta = RUNS5 / cond / tid, RUNS5 / "_meta" / cond / tid
    qf = ws / "questions.json"
    if not (meta / "result.json").exists() or not qf.exists() or (ws / "answer.json").exists() \
            or (meta / "questions.json").exists():
        return ""
    res1 = json.loads((meta / "result.json").read_text())
    sid = res1.get("session_id")
    if not sid or res1.get("is_error"):
        return ""
    questions = read_questions(qf)
    answers, matched, how = answer_questions(tid, questions)
    (meta / "questions.json").write_text(json.dumps({"questions": questions, "answers": answers, "matched": matched,
                                                     "matching": MATCHING, "how": how}, indent=1))
    qf.rename(ws / "questions_asked.json")
    msg = ("Answers to your questions:\n" + "\n".join(f"{i}. {q}\n   Answer: {a}" for i, (q, a) in enumerate(zip(questions, answers), 1))
           + "\n\nContinue with the request now and write answer.json. No further questions can be answered.")
    cmd = [str(RC.CLAUDE), "-p", "--resume", sid, "--model", model, "--dangerously-skip-permissions", "--output-format",
           "json", "--disallowedTools", "WebSearch", "WebFetch"]
    left = max(600.0, timeout_min * 60 - dt1)
    t0 = time.time()
    try:
        with RC.relay(arm, ws, meta / "cfg"):
            r = subprocess.run(RC.sandbox(arm, ws, meta / "cfg", cmd), input=msg, capture_output=True, text=True,
                               timeout=left)
        out, err, rc = r.stdout, r.stderr, r.returncode
    except subprocess.TimeoutExpired as e:
        out = e.stdout.decode() if isinstance(e.stdout, bytes) else (e.stdout or "")
        err, rc = f"TIMEOUT after {left / 60:.0f} min (question round)", -9
    dt2 = time.time() - t0
    try:
        res2 = json.loads(out)
    except json.JSONDecodeError:
        res2 = None
    if (res2 is None and rc != 0 and RC.SANDBOX_FAIL.search(err or "")) or (meta / "cfg" / "relay_sandbox_failed").exists():
        RC.STOP.set()                          # the sandbox did not start in the second round: redo the whole task
        (meta / "result_sandbox_error.txt").write_text((out or "") + "\n" + (err or ""))
        (meta / "result.json").unlink()
        (meta / "questions.json").unlink()
        return " +question round: SANDBOX ERROR (will rerun)"
    if (res2 is None or res2.get("is_error") or rc != 0) and RC.LIMITED.search((out or "") + (err or "")):
        RC.STOP.set()                          # usage limit in the second round: redo the whole task later
        (meta / "result_ratelimited.txt").write_text((out or "") + "\n" + (err or ""))
        (meta / "result.json").unlink()
        (meta / "questions.json").unlink()
        return " +question round: USAGE LIMIT (will rerun)"
    (meta / "result_round1.json").write_text(json.dumps(res1))
    (meta / "stderr_round2.log").write_text(err or "")
    if res2 is None:
        res2 = {"is_error": True, "rc": rc, "error": (err or "")[-2000:]}
    for k in ("total_cost_usd", "num_turns", "duration_ms"):
        if isinstance(res1.get(k), (int, float)):
            res2[k] = (res2.get(k) or 0) + res1[k]
    res2["question_round"] = {"questions": len(questions), "matched": sum(m is not None for m in matched), "rc": rc}
    (meta / "result.json").write_text(json.dumps(res2))
    t = json.loads((meta / "time.json").read_text())
    t.update(seconds=dt1 + dt2, rc=rc, seconds_round1=dt1)
    (meta / "time.json").write_text(json.dumps(t))
    return f" +question round ({sum(m is not None for m in matched)}/{len(questions)} matched)"


DEADLINE = float(os.environ.get("BENCH_DEADLINE") or 0)   # epoch s; ablation chains on embers (bench5_runs/abl_chain.sh)
MIN_FREE_GB = float(os.environ.get("BENCH_MIN_FREE_GB") or 0)   # ablation: no task starts below this free space


def run_one5(cond, arm, model, tid, timeout_min):
    """One task. With $BENCH_DEADLINE set (the ablation's 8-hour embers jobs): no task starts after it, so every session
    that starts ends inside the job; the task is left for the job's successor. With $BENCH_MIN_FREE_GB set: no task
    starts while the runs filesystem (the group's project quota) has less free space; run_loop.sh waits and retries
    (2026-10-31: the quota filled during the ablation). A task whose question round was cut off (result.json of round
    1, questions.json, no result_round1.json: the job ended during the second session) is not finished: redone."""
    meta = RUNS5 / "_meta" / cond / tid
    if (meta / "result.json").exists() and not VA.valid(meta):
        # not a valid result (a cut-off question round, a session killed by a preemption, a sandbox that did not
        # start: harness/verify_ablation.py): the task is not finished; it is redone from a clean folder
        (meta / "result.json").unlink()
    if DEADLINE and time.time() >= DEADLINE and not (meta / "result.json").exists():
        return tid, "not started (time window)", 0.0
    if MIN_FREE_GB and not (meta / "result.json").exists() and shutil.disk_usage(RUNS5).free < MIN_FREE_GB * 1e9:
        return tid, "not started (disk space)", 0.0
    _tls.ws = RUNS5 / cond / tid
    tid_, st, dt = RC.run_one(cond, arm, model, tid, timeout_min)
    if dt > 0:
        st += question_round(cond, arm, model, tid, timeout_min, dt)
    if (RUNS5 / "_meta" / cond / tid / "result.json").exists():
        strip_binaries(RUNS5 / cond / tid)
        SO.strip(RUNS5 / cond / tid)          # MF6 binary output under other names too (harness/strip_outputs.py)
        compress_listings(RUNS5 / cond / tid)
    return tid_, st, dt


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cond", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--arm", required=True, choices=RC.ARMS)
    ap.add_argument("--ids")
    ap.add_argument("--split", default="all", choices=["test", "dev", "all"])
    ap.add_argument("--tier", help="only tasks of these tiers, e.g. S or MHX")
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--timeout-min", type=float, default=120)
    ap.add_argument("--question-matching", default="judge", choices=["keywords", "judge"],
                    help="how a solver's question is matched to the task's missing value: the keyword lists of the "
                         "key, or a small judge model outside the sandbox (keywords as its fallback)")
    ap.add_argument("--bench", default="bench5", choices=["bench5", "expert", "bench4", "bench3", "frontier", "research", "real"],
                    help="task set to run under this harness and header (expert and bench4: use conditions named *_nh)")
    a = ap.parse_args()
    globals()["MATCHING"] = a.question_matching
    if a.bench != "bench5":
        set_bench(a.bench)
    recs = [json.loads(x) for x in (SRC / "tasks.jsonl").read_text().splitlines() if x.strip()]
    ids = a.ids.split(",") if a.ids else [r["id"] for r in recs if (a.split == "all" or r["split"] == a.split)
                                          and (not a.tier or r["tier"] in a.tier)]
    if a.arm in RC.ARM_REPO and not (RC.REPOS / RC.ARM_REPO[a.arm] / "AGENTS.md").exists():
        print(f"missing the toolkit export {RC.REPOS / RC.ARM_REPO[a.arm]}")
        return 2
    RC.RUNS = RUNS5
    RC.prompt = prompt
    RC.gate_settings = gate_settings
    RC.subprocess = types.SimpleNamespace(run=_run_with_inputs, TimeoutExpired=subprocess.TimeoutExpired)
    print(f"{a.bench.upper()} (new header) {a.cond}: {len(ids)} tasks, model {a.model}, arm {a.arm}, {a.jobs} parallel, "
          f"runs in {RUNS5}", flush=True)
    with ThreadPoolExecutor(a.jobs) as ex:
        for tid, st, dt in ex.map(lambda t: run_one5(a.cond, a.arm, a.model, t, a.timeout_min), ids):
            print(f"  {tid:6s} {st:44s} {dt / 60:6.1f} min", flush=True)
    # 2026-10-31: the exit status tells run_loop.sh whether the pass left tasks unfinished (a run loop that only read
    # the printed lines took a pass cut off by an embers preemption for a complete one)
    left = [t for t in ids if not (RUNS5 / "_meta" / a.cond / t / "result.json").exists()]
    print(f"UNFINISHED {len(left)}", flush=True)
    return 4 if left else 0


if __name__ == "__main__":
    sys.exit(main())
