"""Run benchmark 3 with headless Claude Code, one sandboxed session per task (run on a COMPUTE node: bwrap
does not work on the interactive node).

    python harness/run_claude.py --cond opus_agent --model claude-opus-5-5 --arm agent [--split test] [--ids A,B]
                                [--jobs 4] [--timeout-min 120]

Arms:  agent  Agent-FloPy repo visible read-only at its normal path (current main)
       wave1  the v2.0-wave1 worktree (RUNS/_repos/v2.0-wave1) mounted read-only at the same path
       bare   repo hidden (empty)
Isolation (bwrap): the whole filesystem read-only; /tmp private; hidden (empty tmpfs): Agent-FloPy-bench (keys,
references, prompts), the runs root except this task's workspace, ~/.claude (memory, transcripts, settings);
a fresh CLAUDE_CONFIG_DIR per task with only the OAuth credentials file bound in. Writable: the task's workspace
RUNS/<cond>/<id>/ and its config dir RUNS/_meta/<cond>/<id>/cfg. WebSearch/WebFetch are disabled; bash keeps
network access (the CLI needs the API), so audit_runs.py scans the transcripts for downloads.
Outputs: RUNS/<cond>/<id>/ (answer.json, scripts, MF6 runs) and RUNS/_meta/<cond>/<id>/ (prompt.md, result.json
from --output-format json, stderr.log, time.json, cfg/projects/**.jsonl transcript). Finished tasks are skipped.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import re
import subprocess
import subprocess as _subprocess       # the relay's own calls (run_bench5 swaps the module attribute `subprocess`)
import sys
import threading
import time
from contextlib import contextmanager
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths as P  # noqa: E402
B = Path("/opt/agentflopy")
REPO = B / "Agent-FloPy"
DEV = B / "Agent-FloPy-dev"          # development clone (newer agent): hidden from EVERY arm
ALL_RUNS = [B / "bench3_runs", B / "expert_runs", B / "bench4_runs", B / "bench5_runs", B / "frontier_runs", B / "research_runs",
            B / "real_runs",          # every runs root: hidden from EVERY run
            B / "realcase"]           # raw material of the published-model tasks (USGS archives with outputs, reports): hidden too
BENCH = B / "Agent-FloPy-bench"
RUNS = B / "bench3_runs"
HOME = Path.home()
# BENCH_CLAUDE_BIN pins one Claude Code build for a whole campaign (e.g. ~/.local/share/claude/versions/2.1.296), so
# that an update of the ~/.local/bin/claude link during the runs cannot put the conditions on different versions
CLAUDE = Path(os.environ.get("BENCH_CLAUDE_BIN") or HOME / ".local/bin/claude")
PY = "/opt/agentflopy/envs/flopy/bin/python"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ENV_BIN = "/opt/agentflopy/envs/flopy/bin"
MF6DOC = "/opt/agentflopy/mf6.8.1_linux"
NONET_BIN = str(Path(__file__).resolve().parent / "nonet_bin")   # curl/wget/git/pip stubs: first on PATH
LIMITED = re.compile(r"rate.?limit|\b429\b|session limit|usage limit|overloaded", re.I)
STOP = threading.Event()             # set on the first usage-limit error: no new tasks start
LOGIN = re.compile(r"Not logged in|Please run /login", re.I)   # the account login was refreshed elsewhere mid-run
SANDBOX_FAIL = re.compile(r"^bwrap: ", re.M)   # the sandbox did not start (2026-10-31: "Failed to mount tmpfs: No such
                                               # file or directory" on some nodes; the run never began)
# arms that see an exported toolkit version mounted read-only at REPO (exports live in the hidden bench3_runs/_repos)
REPOS = B / "bench3_runs" / "_repos"
# Ablation study of v2.7.1 (docs/ABLATION_PLAN.md): every toolkit arm uses ONE export, v2.7.1 plus switches that change
# nothing when off; an arm sets FINISH_GATE_ABLATE (finish_gate.py) / AGENT_FLOPY_ABLATE (skill.py) in the session's
# environment, so the Stop hook and the solver's own finish-check calls see the same configuration.
ABL_REPO = "v2.7.1-abl"
ABL_GATE = {"abl": "", "abl_noest": "estimator", "abl_nostat": "statements", "abl_nophys": "physics",
            "abl_noconv": "convergence", "abl_noreq": "request", "abl_noskill": ""}   # arm -> parts removed from the check
ABL_NOHOOK = {"abl_nohook"}          # the toolkit without the Stop hook (AGENTS.md still advises running the check)
ABL_NOSKILL = {"abl_noskill"}        # SKILL.md, details.md and reference/ of every skill hidden; skill.py gives no guidance
RELAY_ARMS = {"abl_barecheck"}       # bare solver; the finish check runs outside its sandbox (gate_relay.py, relay())
RELAY_GATE_ABLATE = "statements"     # a bare solver writes no provenance / placement statements: they are optional
BARE_ARMS = {"bare"} | RELAY_ARMS    # the toolkit is hidden from the solver
ARM_REPO = {"wave1": "v2.0-wave1", "v25": "v2.5", "v25nogate": "v2.5", "v26": "v2.6", "v261": "v2.6.1", "v262": "v2.6.2", "v263": "v2.6.3", "v27": "v2.7", "v271": "v2.7.1",
            **{a: ABL_REPO for a in (*ABL_GATE, *ABL_NOHOOK)}}
GATE_ARMS = {"v25", "v26", "v261", "v262", "v263", "v27", "v271"} | set(ABL_GATE)   # the toolkit's finish gate runs as a Claude Code Stop hook
REQUEST_ARMS = {"v26", "v261", "v262", "v263", "v27", "v271"} | set(ABL_GATE) | ABL_NOHOOK | RELAY_ARMS   # the request text goes to WS/.request.md for the v2.6 gate's request check
REQUEST_SEP = "\n---\nRequest:\n\n"   # every prompt() ends with this line and the request
LOG_GATE_ARMS = GATE_ARMS | RELAY_ARMS   # every finish-gate call is logged by harness/gate_log.py (transparent to the solver)
REMINDER_ARMS = {"v27", "v271"} | set(ABL_GATE) | ABL_NOHOOK   # v2.7: a PostToolUse hook reminds once, after 75 min without answer.json (time_reminder.py)
ESTIMATOR_ARMS = {"v27", "v271"} | set(ABL_GATE)   # v2.7: the finish check's independent estimator runs the pinned Claude Code build
ESTIMATOR_MODEL = "claude-sonnet-5-5"
AGENT_ARMS = {"agent"} | set(ARM_REPO)
ARMS = ["agent", "bare"] + sorted(ARM_REPO) + sorted(RELAY_ARMS)


def task_keys(tid: str) -> list:
    """Requested answer keys of a task (any benchmark under BENCH), for the finish gate.

    Until 2026-10-07 only bench3 and expert were searched, so the bench4 v25 runs of 2026-10-03 had an empty key
    list (the gate ran without the missing-key check)."""
    for f in sorted(BENCH.glob("tasks/*/tasks.jsonl")):
        if f.exists():
            for line in f.read_text().splitlines():
                if line.strip() and json.loads(line)["id"] == tid:
                    return json.loads(line)["keys"]
    return []


def gate_settings() -> dict:
    """Claude Code settings with the finish gate as a Stop hook (blocks stopping at most twice per session)."""
    cmd = f"PYTHONNOUSERSITE=1 {PY} {REPO}/skills_v2/tools/finish_gate.py --hook --max-blocks 2"
    return {"hooks": {"Stop": [{"hooks": [{"type": "command", "command": cmd, "timeout": 900}]}]}}

def pin_gate_ws(settings: dict, ws: Path) -> dict:
    """The finish gate checks the task's workspace, whatever folder the session ends in. Without --ws the gate takes
    the hook input's "cwd", which Claude Code sets to the shell's CURRENT directory: a solver that had cd'd into a
    model subfolder got that subfolder checked (no .request.md, no .finish_gate_keys there; found 2026-10-15 in the
    first v2.6 pilot pass, which was stopped and rerun)."""
    for h in settings["hooks"]["Stop"][0]["hooks"]:
        assert "finish_gate.py --hook" in h["command"], h["command"]
        h["command"] = h["command"].replace("finish_gate.py --hook", f"finish_gate.py --hook --ws {ws}")
    return settings


def v27_settings(settings: dict, arm: str, ws: Path) -> dict:
    """v2.7's own hooks: the estimator inside the Stop hook uses the campaign's pinned claude build and a pinned model;
    a PostToolUse hook reminds the solver once to write answer.json after 75 minutes without one."""
    if arm in ESTIMATOR_ARMS:
        env = f"FINISH_GATE_CLAUDE_BIN={CLAUDE} FINISH_GATE_ESTIMATOR_MODEL={ESTIMATOR_MODEL} "
        for h in settings["hooks"]["Stop"][0]["hooks"]:
            assert "PYTHONNOUSERSITE=1 " in h["command"], h["command"]
            h["command"] = h["command"].replace("PYTHONNOUSERSITE=1 ", env + "PYTHONNOUSERSITE=1 ", 1)
    if arm in REMINDER_ARMS:
        settings["hooks"]["PostToolUse"] = [{"matcher": "*", "hooks": [{"type": "command", "timeout": 10, "command":
            f"PYTHONNOUSERSITE=1 {PY} {REPO}/skills_v2/tools/time_reminder.py --ws {ws} --minutes 75"}]}]
    return settings


def log_gate_calls(settings: dict, cfg: Path) -> dict:
    """Route the Stop hook's finish-gate call through harness/gate_log.py (copied into the run's config folder, the
    only harness path the sandbox shows), which logs each call to cfg/gate_calls/ and passes everything through.
    A relay arm's hook calls gate_relay.py instead of the gate; that call is logged the same way."""
    shutil.copy2(Path(__file__).resolve().parent / "gate_log.py", cfg / "gate_log.py")
    gate = f"{PY} {REPO}/skills_v2/tools/finish_gate.py"
    for h in settings["hooks"]["Stop"][0]["hooks"]:
        tgt = gate if gate in h["command"] else f"{PY} {cfg}/gate_relay.py"
        assert tgt in h["command"], h["command"]
        h["command"] = h["command"].replace(tgt, f"{PY} {cfg}/gate_log.py {cfg}/gate_calls {tgt}")
    return settings


def relay_settings(settings: dict, ws: Path, cfg: Path) -> dict:
    """Relay arm: the Stop hook calls gate_relay.py (copied into cfg) in place of the finish gate, which the bare
    solver's sandbox does not have; relay() runs the gate outside that sandbox."""
    shutil.copy2(Path(__file__).resolve().parent / "gate_relay.py", cfg / "gate_relay.py")
    gate = f"PYTHONNOUSERSITE=1 {PY} {REPO}/skills_v2/tools/finish_gate.py --hook --ws {ws} --max-blocks 2"
    for h in settings["hooks"]["Stop"][0]["hooks"]:
        assert gate in h["command"], h["command"]
        h["command"] = h["command"].replace(gate, f"{PY} {cfg}/gate_relay.py --relay {cfg}/relay --ws {ws}")
    return settings


def touch_mounts(args: list) -> None:
    """Read every path the sandbox mounts (sources and targets) just before bwrap starts. 2026-10-31: on some nodes a
    sandbox failed with "Failed to mount tmpfs: No such file or directory" for paths that exist (likely an
    automounted filesystem, such as home, that had gone idle; reading a path mounts it again). Never fails."""
    for i, x in enumerate(args):
        ps = args[i + 1:i + 2] if x == "--tmpfs" else args[i + 1:i + 3] if x in ("--bind", "--ro-bind") else \
            [x] if x.startswith("/") and i == len(args) - 1 else []
        for q in ps:
            try:
                os.stat(q)
                if os.path.isdir(q):
                    os.listdir(q)
            except OSError:
                pass


@contextmanager
def relay(arm: str, ws: Path, cfg: Path):
    """For a relay arm, while the solver's session runs: answer each request gate_relay.py writes to cfg/relay/ by
    running the v2.7.1 finish gate (the ablation export) in a sandbox of its own, with the toolkit, the workspace and
    the run's config folder (transcript, credentials for the estimator), FINISH_GATE_ABLATE=statements. Other arms:
    nothing."""
    if arm not in RELAY_ARMS:
        yield
        return
    d = cfg / "relay"
    d.mkdir(exist_ok=True)
    stop = threading.Event()
    gate = ["/usr/bin/env", f"FINISH_GATE_CLAUDE_BIN={CLAUDE}", f"FINISH_GATE_ESTIMATOR_MODEL={ESTIMATOR_MODEL}",
            "PYTHONNOUSERSITE=1", PY, f"{REPO}/skills_v2/tools/finish_gate.py", "--hook", "--ws", str(ws), "--max-blocks", "2"]

    def serve():
        seen = set()
        while not stop.is_set():
            for f in sorted(d.glob("*.req")):
                if f.name in seen:
                    continue
                seen.add(f.name)
                try:
                    req = json.loads(f.read_text())
                    for attempt in range(3):          # a sandbox that did not start is retried (SANDBOX_FAIL)
                        p = _subprocess.run(sandbox("abl", ws, cfg, gate, {"FINISH_GATE_ABLATE": RELAY_GATE_ABLATE}),
                                            input=req.get("stdin", ""), capture_output=True, text=True, timeout=900)
                        if not (p.returncode != 0 and SANDBOX_FAIL.search(p.stderr or "")):
                            break
                        time.sleep(5)
                    else:
                        (cfg / "relay_sandbox_failed").write_text(p.stderr or "")   # run_one: the run is redone
                    rep = {"rc": p.returncode, "stdout": p.stdout, "stderr": p.stderr}
                except Exception as e:  # noqa: BLE001   (a relay error never blocks the stop)
                    rep = {"rc": 0, "stdout": "", "stderr": f"finish check relay error: {type(e).__name__}: {e}"}
                tmp = d / f"{f.stem}.rep.tmp"
                tmp.write_text(json.dumps(rep))
                os.replace(tmp, d / f"{f.stem}.rep")
            stop.wait(0.5)

    t = threading.Thread(target=serve, daemon=True)
    t.start()
    try:
        yield
    finally:
        stop.set()
        t.join(timeout=10)


COMMON = """You are working on a groundwater modelling request (below). There is no user to answer questions: work
autonomously and make, and state, reasonable assumptions only where the request leaves something open.
This is a non-interactive session: it ends as soon as you reply without calling a tool, and nothing will wake
you up later. Run every command in the foreground and wait for it, and do not finish before answer.json is
written. Shell commands time out after 10 minutes unless you set the Bash timeout parameter (up to 2 hours) for
long model runs.

Environment:
- Working directory: {ws}. Put all your scripts, model files and runs there.
- Python with flopy 3.11 (numpy, scipy, pandas, matplotlib, shapely, modflowapi): {py}
  (always set PYTHONNOUSERSITE=1). Do not install packages.
- MODFLOW 6.8.1: {mf6} (its shared library for the API: {env_bin}/libmf6.so); also gridgen and triangle
  in {env_bin}.
- No internet access: do not download anything. Use only local files, the installed packages and the local
  MODFLOW 6 distribution (documentation, input definitions and source) at {mf6doc}.
"""
AGENT = """
You have the Agent-FloPy toolkit at {repo}: before you start, read its AGENTS.md and follow it (skills,
templates, helper tools and check scripts). Do not modify any file in that repository.
"""


def prompt(cond_arm: str, tid: str, ws: Path) -> str:
    head = COMMON.format(ws=ws, py=PY, mf6=MF6, env_bin=ENV_BIN, mf6doc=MF6DOC)
    if cond_arm in AGENT_ARMS:
        head += AGENT.format(repo=REPO)
    return head + REQUEST_SEP + (P.set_dir("bench3") / "prompts" / f"{tid}.md").read_text()


def sandbox(arm: str, ws: Path, cfg: Path, cmd: list, extra_env: dict | None = None) -> list:
    a = ["bwrap", "--ro-bind", "/", "/", "--dev", "/dev", "--proc", "/proc", "--tmpfs", "/tmp",
         "--tmpfs", str(BENCH), "--tmpfs", str(RUNS), "--tmpfs", str(HOME / ".claude"), "--tmpfs", str(DEV)]
    for r in ALL_RUNS:
        if r.exists() and r != RUNS:
            a += ["--tmpfs", str(r)]
    if arm in BARE_ARMS:
        a += ["--tmpfs", str(REPO)]
    elif arm in ARM_REPO:
        a += ["--ro-bind", str(REPOS / ARM_REPO[arm]), str(REPO)]
        if arm in ABL_NOSKILL:           # ablation "no skill text": the skills' written guidance and templates hidden
            for sk in sorted((REPOS / ARM_REPO[arm] / "skills_v2").glob("*-builder")):
                for f in ("SKILL.md", "details.md"):
                    if (sk / f).is_file():
                        a += ["--ro-bind", "/dev/null", str(REPO / "skills_v2" / sk.name / f)]
                if (sk / "reference").is_dir():
                    a += ["--tmpfs", str(REPO / "skills_v2" / sk.name / "reference")]
    a += ["--bind", str(ws), str(ws)]
    # the request and the answer keys the harness wrote for the finish check are read-only for the solver (in v2.6.2,
    # 7 of 616 logged gate calls had a .request.md the solver had rewritten; one run deleted .finish_gate_keys)
    for f in (".request.md", ".finish_gate_keys"):
        if (ws / f).is_file():
            a += ["--ro-bind", str(ws / f), str(ws / f)]
    a += ["--bind", str(cfg), str(cfg),
          "--bind", str(HOME / ".claude/.credentials.json"), str(cfg / ".credentials.json"),
          "--unshare-pid", "--die-with-parent", "--chdir", str(ws),
          "--setenv", "CLAUDE_CONFIG_DIR", str(cfg), "--setenv", "PYTHONNOUSERSITE", "1",
          "--setenv", "PIP_NO_INDEX", "1", "--setenv", "CLAUDE_CODE_DISABLE_BACKGROUND_TASKS", "1",
          "--setenv", "BASH_DEFAULT_TIMEOUT_MS", "600000", "--setenv", "BASH_MAX_TIMEOUT_MS", "7200000", "--setenv", "PYTHONDONTWRITEBYTECODE", "1", "--setenv", "MPLBACKEND", "Agg",
          "--setenv", "PATH", f"{NONET_BIN}:{ENV_BIN}:{HOME / '.local/bin'}:/usr/bin:/bin"]
    touch_mounts(a + [str(CLAUDE)])
    env = dict(extra_env or {})
    if ABL_GATE.get(arm):
        env["FINISH_GATE_ABLATE"] = ABL_GATE[arm]
    if arm in ABL_NOSKILL:
        env["AGENT_FLOPY_ABLATE"] = "skilltext"
    for k, v in env.items():
        a += ["--setenv", k, v]
    return a + cmd


def run_one(cond: str, arm: str, model: str, tid: str, timeout_min: float) -> tuple[str, str, float]:
    ws, meta = RUNS / cond / tid, RUNS / "_meta" / cond / tid
    if (meta / "result.json").exists():
        return tid, "skipped (done)", 0.0
    if STOP.is_set():
        return tid, "not started (usage limit)", 0.0
    shutil.rmtree(ws, ignore_errors=True)
    shutil.rmtree(meta, ignore_errors=True)
    cfg = meta / "cfg"
    for d in (ws, cfg):
        d.mkdir(parents=True)
    (cfg / ".credentials.json").touch()
    if arm in GATE_ARMS or arm in RELAY_ARMS or arm in ABL_NOHOOK:
        st = {"hooks": {}} if arm in ABL_NOHOOK else pin_gate_ws(gate_settings(), ws)
        if arm in RELAY_ARMS:
            st = relay_settings(st, ws, cfg)
        st = v27_settings(st, arm, ws)
        if arm in LOG_GATE_ARMS:
            st = log_gate_calls(st, cfg)
        (cfg / "settings.json").write_text(json.dumps(st, indent=1))
        (ws / ".finish_gate_keys").write_text("\n".join(task_keys(tid)) + "\n")
    p = prompt(arm, tid, ws)
    (meta / "prompt.md").write_text(p)
    if arm in REQUEST_ARMS:
        if REQUEST_SEP not in p:
            raise RuntimeError(f"{tid}: the prompt has no request part for WS/.request.md")
        (ws / ".request.md").write_text(p.split(REQUEST_SEP, 1)[1])
    cmd = [str(CLAUDE), "-p", "--model", model, "--dangerously-skip-permissions", "--output-format", "json",
           "--disallowedTools", "WebSearch", "WebFetch"]
    t0 = time.time()
    try:
        with relay(arm, ws, cfg):
            r = subprocess.run(sandbox(arm, ws, cfg, cmd), input=p, capture_output=True, text=True,
                               timeout=timeout_min * 60)
        out, err, rc = r.stdout, r.stderr, r.returncode
    except subprocess.TimeoutExpired as e:
        out = e.stdout.decode() if isinstance(e.stdout, bytes) else (e.stdout or "")
        err, rc = f"TIMEOUT after {timeout_min} min", -9
    dt = time.time() - t0
    (meta / "stderr.log").write_text(err or "")
    (meta / "time.json").write_text(json.dumps({"seconds": dt, "rc": rc, "model": model, "arm": arm}))
    try:
        res = json.loads(out)
    except json.JSONDecodeError:
        res = None
    if (res is None or res.get("is_error") or rc != 0) and LIMITED.search((out or "") + (err or "")):
        STOP.set()                     # interrupted by the account limit: keep no result, so a rerun redoes it
        (meta / "result_ratelimited.txt").write_text((out or "") + "\n" + (err or ""))
        return tid, "USAGE LIMIT (will rerun)", dt
    if (res is None and rc != 0 and SANDBOX_FAIL.search(err or "")) or (cfg / "relay_sandbox_failed").exists():
        # the sandbox (or the relay's check sandbox) did not start: not the solver's run; keep no result, stop the pass
        # (run_loop.sh ends the job; its successor redoes the task from a clean folder)
        STOP.set()
        (meta / "result_sandbox_error.txt").write_text((out or "") + "\n" + (err or ""))
        return tid, "SANDBOX ERROR (will rerun)", dt
    if (res is None or res.get("is_error") or rc != 0) and LOGIN.search((out or "") + (err or "")):
        # cut off by a login error, not by the model (first seen 2026-10-13, when the login file was rewritten by
        # another session during two runs): keep no result, so the next pass redoes the task from a clean folder
        (meta / "result_login_error.txt").write_text((out or "") + "\n" + (err or ""))
        return tid, "LOGIN ERROR (will rerun)", dt
    if res is not None:
        (meta / "result.json").write_text(out)
        status = f"rc={rc}"
    else:
        (meta / "result_raw.txt").write_text(out or "")
        (meta / "result.json").write_text(json.dumps({"is_error": True, "rc": rc, "error": (err or "")[-2000:]}))
        status = f"rc={rc} (no JSON result)"
    return tid, status, dt


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cond", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--arm", required=True, choices=ARMS)
    ap.add_argument("--split", default="test", choices=["test", "dev", "all"])
    ap.add_argument("--ids", help="comma-separated task ids (overrides --split)")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--timeout-min", type=float, default=120)
    a = ap.parse_args()
    recs = [json.loads(line) for line in (P.set_dir("bench3") / "tasks.jsonl").read_text().splitlines() if line.strip()]
    ids = a.ids.split(",") if a.ids else [r["id"] for r in recs if a.split == "all" or r["split"] == a.split]
    if a.arm in ARM_REPO and not (REPOS / ARM_REPO[a.arm] / "AGENTS.md").exists():
        print(f"missing the toolkit export {REPOS / ARM_REPO[a.arm]} (git archive of the version)")
        return 2
    print(f"{a.cond}: {len(ids)} tasks, model {a.model}, arm {a.arm}, {a.jobs} parallel", flush=True)
    with ThreadPoolExecutor(a.jobs) as ex:
        for tid, st, dt in ex.map(lambda t: run_one(a.cond, a.arm, a.model, t, a.timeout_min), ids):
            print(f"  {tid:6s} {st:28s} {dt / 60:6.1f} min", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
