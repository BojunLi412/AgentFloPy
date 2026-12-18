"""Is a run of the ablation study a valid result, and is a condition complete? (docs/ABLATION_PLAN.md)

    python harness/verify_ablation.py COND            exit 0 when all 311 tasks of COND have a valid result
    python harness/verify_ablation.py --list-bad      print the meta folders of results that are not valid

A result is valid when result.json exists, a question round (if any) finished (result_round1.json), and the session
was not killed by a signal other than the harness's own 120-minute limit (time.json rc < 0 or 128+n, stderr not
"TIMEOUT"): 2026-10-31, embers preemption killed sessions and tore down the job's /tmp, so sandboxes failed to start.
"""
import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import progress_v271 as P  # noqa: E402

SETS = [("bench3_runs", None, 133), ("bench5_runs", "dev", 14), ("expert_runs", None, 24), ("bench4_runs", None, 60),
        ("bench5_runs", "test", 80)]


def valid(meta: Path) -> bool:
    if not (meta / "result.json").is_file():
        return False
    if (meta / "questions.json").exists() and not (meta / "result_round1.json").exists():
        return False
    try:
        t = json.loads((meta / "time.json").read_text())
        res = json.loads((meta / "result.json").read_text())
    except (OSError, ValueError):
        return False
    rc = t.get("rc", 0)
    err = "".join((meta / f).read_text(errors="replace")[:200] for f in ("stderr.log", "stderr_round2.log")
                  if (meta / f).exists())          # a time limit in the question round is logged in round 2's stderr
    if (rc is not None and (rc < 0 or rc >= 128)) and "TIMEOUT after" not in err:
        return False
    if res.get("is_error") and "bwrap" in str(res.get("error") or ""):
        return False
    return True


def task_ids():
    ids5 = P.split_ids("bench5_runs")
    import paths as PA
    out = []
    for root, split, n in SETS:
        if root == "bench5_runs":
            ids = sorted(ids5[split])
        else:
            name = root.replace("_runs", "")
            recs = [json.loads(x) for x in (PA.set_dir(name) / "tasks.jsonl").read_text().splitlines() if x.strip()]
            ids = sorted(r["id"] for r in recs if root == "bench3_runs" or r.get("split") == "test")
        assert len(ids) == n, (root, split, len(ids))
        out += [(root, t) for t in ids]
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("cond", nargs="?")
    ap.add_argument("--list-bad", action="store_true")
    a = ap.parse_args()
    if a.list_bad:
        for meta in sorted(P.ROOT.glob("*_runs/_meta/*_abl_*/*")):
            if (meta / "result.json").exists() and not valid(meta):
                print(meta)
        return 0
    todo = [(r, t) for r, t in task_ids() if not valid(P.ROOT / r / "_meta" / a.cond / t)]
    print(f"{a.cond}: {311 - len(todo)}/311 valid" + (f"; missing e.g. {todo[:3]}" if todo else ""))
    return 0 if not todo else 1


if __name__ == "__main__":
    sys.exit(main())
