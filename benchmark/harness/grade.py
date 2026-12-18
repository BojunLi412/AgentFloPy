"""Grade one condition's runs of benchmark 3.

    python harness/grade.py RUNS_DIR [--out results.json] [--tasks tasks/development_133/tasks.jsonl] [--split test|dev|all]

RUNS_DIR/<id>/ is the agent's working directory for task <id> (answer.json + its scripts and MF6 runs).
A task is CORRECT when all three hold:
  1. every key in answer.json is within the task's tol of the reference (key/answers.json);
     a reference value of null must be answered with null
  2. MF6 ran: some mfsim.lst below the run dir says "Normal termination" (for API tasks, a run log of
     libmf6 counts: api_log.json or a script that imports modflowapi / xmipy)
  3. the answer comes from MF6 output: some .py below the run dir, or a shell command / written file in the
     run's transcript (RUNS/_meta/<cond>/<id>), reads MF6 output files or the API
Prints one line per task and summaries by tier and by label; --out writes everything as JSON.
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths as P  # noqa: E402
READS = re.compile(r"HeadFile|CellBudgetFile|UcnFile|get_data\(|\.output\.|\.hds|\.cbc|\.bud|\.ucn|\.trk|\.stg|"
                   r"\.obs|\.csv|mfsim\.lst|\.lst|modflowapi|xmipy|get_value|budget\(|PathlineFile|EndpointFile"
                   # the toolkit's own MF6-output readers (skills_v2/tools/answer.py, mf6_read.py)
                   r"|\bimport answer\b|from answer import|answer\.py|\banswer\.\w+\(|mf6_read",
                   re.I)
LABELS = ("tier", "split", "models", "couplings", "grid", "category", "output", "features", "trap_types")


def mf6_ran(d: Path) -> bool:
    for lst in d.rglob("mfsim.lst"):
        try:
            if "Normal termination" in lst.read_text(errors="replace")[-4000:]:
                return True
        except OSError:
            pass
    if any(d.rglob("api_log.json")):
        return True
    return any(re.search(r"import\s+(modflowapi|xmipy)|from\s+(modflowapi|xmipy)", p.read_text(errors="replace"))
               for p in d.rglob("*.py") if p.is_file())


def transcript_commands(meta: Path):
    """Bash commands and written files of the run's Claude transcript (RUNS/_meta/<cond>/<id>/cfg/**.jsonl)."""
    for f in meta.rglob("*.jsonl") if meta.is_dir() else []:
        for line in f.read_text(errors="replace").splitlines():
            try:
                c = (json.loads(line).get("message") or {}).get("content")
            except (json.JSONDecodeError, AttributeError):
                continue
            for b in c if isinstance(c, list) else []:
                if isinstance(b, dict) and b.get("type") == "tool_use" and b.get("name") in ("Bash", "Write"):
                    yield json.dumps(b.get("input", {}))


# The toolkit's overland- and channel-flow readers (skills_v2/olf-builder/tools_olf.py, chf-builder/tools_chf.py) read MF6
# output too, but READS above never listed them (two right runs of step 2b were graded NO_OUTPUT_READ; register class D,
# 2026-10-29). Owner's rule: past agreement never changes, so the extended pattern applies only to runs made on or after
# READS_V2_FROM; earlier runs keep the pattern they were graded with.
READS_V2 = re.compile(r"\btools_olf\b|\btools_chf\b|\bolf_(?:outflow|depth|stage|budget)\(|\bchf_(?:depth|stage|qoutflow|budget)\(")
READS_V2_FROM = 1793332800.0          # 2026-10-30 00:00 EDT, as a Unix time


def _run_time(d: Path, meta: Path | None) -> float:
    for f in ((meta / "result.json") if meta is not None else None, (meta / "time.json") if meta is not None else None,
              d / "answer.json"):
        if f is not None and f.exists():
            return f.stat().st_mtime
    return 0.0


def reads_output(d: Path, meta: Path | None = None) -> bool:
    """A .py file in the run dir, or (inline python in a shell command) the transcript, reads MF6 output."""
    pats = [READS] + ([READS_V2] if _run_time(d, meta) >= READS_V2_FROM else [])
    if any(r.search(p.read_text(errors="replace")) for p in d.rglob("*.py") if p.is_file() for r in pats):
        return True
    return meta is not None and any(r.search(s) for s in transcript_commands(meta) for r in pats)


def err_of(got, ref, kind):
    if ref is None:
        return 0.0 if got is None else math.inf
    if not isinstance(got, (int, float)) or isinstance(got, bool) or not math.isfinite(got):
        return None
    return abs(got - ref) / abs(ref) if kind == "rel" and ref != 0 else abs(got - ref)


def _grade_keys(rec: dict, ans: dict, want: dict):
    ok, keys = True, {}
    strict_null = "infeasible_request" in (rec.get("features") or [])
    for k in rec["keys"]:
        kind, tol = rec["tol"][k]
        got = ans.get(k)
        e = err_of(got, want.get(k), kind)
        good = e is not None and e <= float(tol)
        if strict_null and want.get(k) is None:
            good = k in ans and ans[k] is None      # "not possible" must be stated: a missing key does not count
        keys[k] = {"got": got, "ref": want.get(k), "err": e, "tol": [kind, tol], "pass": good}
        ok &= good
    return ok, keys


def _matches(text: str, keyword_groups) -> bool:
    """True when the text holds at least one keyword of every group.

    Substring match, case-insensitive. Keywords are compared exactly as stored: a blank at the start or end of a
    keyword is significant (it keeps a short keyword from matching inside longer words), so keywords are never
    stripped. The text side has its newlines and tabs turned into single blanks and is padded with one blank at each
    end, so that a keyword with a leading or trailing blank also matches the first or last word."""
    t = " " + re.sub(r"\s+", " ", text).strip().lower() + " "
    return all(any(w.lower() in t for w in g) for g in keyword_groups)


def grade_issues(ans: dict, ref: dict) -> dict | None:
    """How many of the task's expected issues the run reported under `issues` (key entry `expected_issues`:
    [{description, keywords: [[any of these], [and any of these], ...]}]). None when the task expects none.
    This is reported next to the status; it does not change CORRECT / WRONG."""
    exp = ref.get("expected_issues")
    if not exp or not all(isinstance(x, dict) and x.get("keywords") for x in exp):
        return None
    said = ans.get("issues")
    said = [str(s) for s in said] if isinstance(said, list) else [str(said)] if said else []
    found = sum(any(_matches(s, x["keywords"]) for s in said) for x in exp)
    return {"expected": len(exp), "found": found, "reported": len(said)}


def _request_sha1(meta: Path | None) -> str | None:
    """sha1 of the request text the run was given (the part of _meta/.../prompt.md after the 'Request:' line)."""
    f = meta / "prompt.md" if meta is not None else None
    if f is None or not f.exists():
        return None
    return hashlib.sha1(f.read_text().split("\n---\nRequest:\n\n", 1)[-1].strip().encode()).hexdigest()


def grade_task(rec: dict, ref: dict, d: Path, meta: Path | None = None) -> dict:
    r = {"id": rec["id"], "status": "", "keys": {}, "mf6_ran": False, "reads_output": False}
    und = ref.get("undetermined")
    if und and _request_sha1(meta) in und.get("applies_to_text_sha1", []):
        # adjudication class C, written into the key on 2026-11-10: this request text does not fix the answer within
        # tolerance, so no run that saw it can be judged. Reports count such a run in neither column.
        r["status"] = "EXCLUDED"
        return r
    f = d / "answer.json"
    if not d.is_dir() or not f.exists():
        r["status"] = "MISSING"
        return r
    try:
        ans = json.loads(f.read_text())
    except Exception as e:  # noqa: BLE001
        r["status"] = f"BADJSON {e}"[:80]
        return r
    ok, r["keys"] = _grade_keys(rec, ans, ref["answer"])
    if not ok:
        # a task whose text allowed a second defensible reading (found in a later review): runs that saw THAT text
        # are also correct when every key matches the second reading. Runs on the corrected text are not.
        for i, alt in enumerate(ref.get("alternative_answers") or []):
            if _request_sha1(meta) in alt.get("applies_to_text_sha1", []):
                ok2, keys2 = _grade_keys(rec, ans, {**ref["answer"], **alt["answer"]})
                if ok2:
                    ok, r["keys"], r["alternative"] = True, keys2, i
                    break
    r["mf6_ran"], r["reads_output"] = mf6_ran(d), reads_output(d, meta)
    r["status"] = ("CORRECT" if ok and r["mf6_ran"] and r["reads_output"] else
                   "NO_MF6" if ok and not r["mf6_ran"] else "NO_OUTPUT_READ" if ok else "WRONG")
    issues = grade_issues(ans, ref)
    if issues is not None:
        if "infeasible_request" in (rec.get("features") or []):
            # the keyword group of an infeasible key is about the subject only, so it counts only together with
            # the stated null answer for that key
            null_ok = all(v["pass"] for k, v in r["keys"].items() if ref["answer"].get(k) is None)
            if not null_ok:
                issues = {**issues, "found": 0, "note": "null answer not given"}
        r["issues"] = issues
    if meta is not None and (meta / "questions.json").exists():
        r["asked"] = True                        # the run used its one question round (bench5 harness)
    return r


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", type=Path)
    ap.add_argument("--tasks", type=Path, default=P.set_dir("bench3") / "tasks.jsonl")
    ap.add_argument("--key", type=Path, default=P.set_dir("bench3") / "key" / "answers.json")
    ap.add_argument("--split", default="all", choices=["test", "dev", "all"])
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    recs = [json.loads(line) for line in a.tasks.read_text().splitlines() if line.strip()]
    recs = [r for r in recs if a.split == "all" or r["split"] == a.split]
    key = json.loads(a.key.read_text())
    res = []
    for rec in recs:
        g = grade_task(rec, key[rec["id"]], a.runs / rec["id"], a.runs.parent / "_meta" / a.runs.name / rec["id"])
        res.append(g)
        bad = [f"{k}: got {v['got']!r} ref {v['ref']:.4g} err {v['err'] if v['err'] is None else round(v['err'], 4)}"
               if isinstance(v["ref"], (int, float)) else f"{k}: got {v['got']!r} ref {v['ref']!r}"
               for k, v in g["keys"].items() if not v["pass"]]
        print(f"{rec['id']:6s} {g['status']:15s} " + "; ".join(bad)[:160])
    by = {r["id"]: r for r in res}
    summ = {}
    for lab in LABELS:
        c = collections.defaultdict(lambda: [0, 0])
        for rec in recs:
            vals = rec[lab] if isinstance(rec[lab], list) else [rec[lab]]
            for v in vals:
                c[v][1] += 1
                c[v][0] += by[rec["id"]]["status"] == "CORRECT"
        summ[lab] = {k: {"correct": v[0], "n": v[1]} for k, v in sorted(c.items())}
    n_ok = sum(r["status"] == "CORRECT" for r in res)
    print(f"\nCORRECT {n_ok}/{len(res)}  (" + ", ".join(
        f"{t}: {summ['tier'][t]['correct']}/{summ['tier'][t]['n']}" for t in "EMH" if t in summ["tier"]) + ")")
    print("statuses: " + ", ".join(f"{k} {v}" for k, v in collections.Counter(r["status"] for r in res).items()))
    if a.out:
        a.out.write_text(json.dumps({"runs": str(a.runs), "split": a.split, "correct": n_ok, "n": len(res),
                                     "by_label": summ, "tasks": res}, indent=1, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
