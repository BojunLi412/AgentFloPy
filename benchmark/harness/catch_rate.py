"""How often would Agent-FloPy's check_all have flagged a wrong answer? (no model calls)

    python harness/catch_rate.py COND [COND ...] [--split test] [--jobs 8] [--out bench3_runs/catch_<conds>.json]

For every finished task of each condition: grade it (grade.py), run skills_v2/tools/check_all.py with default
options on the run's workspace (every folder below RUNS/<cond>/<id> that holds an mfsim.nam), and record
FAIL / WARN counts. Reports, per condition and tier:
  catch rate   = wrong answers with >= 1 FAIL (strict) or >= 1 FAIL/WARN (loose)
  false alarms = correct answers with >= 1 FAIL (strict) or >= 1 FAIL/WARN (loose)
check_all output per task is saved to RUNS/_catch/<cond>/<id>.txt.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths as P  # noqa: E402
sys.path.insert(0, str(HERE))
import grade as G  # noqa: E402

RUNS = Path("/opt/agentflopy/bench3_runs")
CHECK_ALL = Path("/opt/agentflopy/Agent-FloPy/skills_v2/tools/check_all.py")
PY = "/opt/agentflopy/envs/flopy/bin/python"
ENV = {"PYTHONNOUSERSITE": "1", "PYTHONDONTWRITEBYTECODE": "1", "MPLBACKEND": "Agg", "PATH": "/usr/bin:/bin",
       "HOME": str(Path.home())}


def sims(ws: Path) -> list[Path]:
    """Simulation folders: every folder with an mfsim.nam that has also been run (mfsim.lst)."""
    return sorted({p.parent for p in ws.rglob("mfsim.nam") if (p.parent / "mfsim.lst").exists()})


def check(cond: str, tid: str) -> dict:
    ws = RUNS / cond / tid
    out_dir = RUNS / "_catch" / cond
    out_dir.mkdir(parents=True, exist_ok=True)
    texts, fails, warns = [], 0, 0
    for s in sims(ws)[:6]:                       # cap: some runs keep dozens of sensitivity workspaces
        try:
            p = subprocess.run([PY, str(CHECK_ALL), str(s)], capture_output=True, text=True, env=ENV, timeout=1200)
            txt = p.stdout + p.stderr
        except subprocess.TimeoutExpired:
            txt = "TIMEOUT"
        texts.append(f"##### {s}\n{txt}")
        fails += sum(1 for l in txt.splitlines() if l.startswith("[FAIL]"))
        warns += sum(1 for l in txt.splitlines() if l.startswith("[WARN]"))
    (out_dir / f"{tid}.txt").write_text("\n".join(texts) or "no run simulation found")
    return {"n_sims": len(sims(ws)), "fails": fails, "warns": warns}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("conds", nargs="+")
    ap.add_argument("--split", default="test")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    recs = [json.loads(x) for x in (P.set_dir("bench3") / "tasks.jsonl").read_text().splitlines() if x.strip()]
    recs = [r for r in recs if a.split == "all" or r["split"] == a.split]
    key = json.loads((P.set_dir("bench3") / "key" / "answers.json").read_text())
    rows = []
    jobs = [(c, r) for c in a.conds for r in recs if (RUNS / "_meta" / c / r["id"] / "result.json").exists()]

    def one(cr):
        c, r = cr
        g = G.grade_task(r, key[r["id"]], RUNS / c / r["id"], RUNS / "_meta" / c / r["id"])
        k = check(c, r["id"])
        return {"cond": c, "id": r["id"], "tier": r["tier"], "correct": g["status"] == "CORRECT",
                "status": g["status"], **k}

    with ThreadPoolExecutor(a.jobs) as ex:
        for row in ex.map(one, jobs):
            rows.append(row)
            print(f"{row['cond']:12s} {row['id']:6s} {row['status']:14s} sims={row['n_sims']:2d} "
                  f"FAIL={row['fails']:3d} WARN={row['warns']:3d}", flush=True)
    print()
    for c in a.conds:
        for tier in ("E", "M", "H", "all"):
            rr = [x for x in rows if x["cond"] == c and (tier == "all" or x["tier"] == tier)]
            wrong = [x for x in rr if not x["correct"]]
            right = [x for x in rr if x["correct"]]
            if not rr:
                continue
            f = lambda xs, loose: sum(1 for x in xs if x["fails"] or (loose and x["warns"]))  # noqa: E731
            print(f"{c:12s} {tier:3s} wrong {len(wrong):2d}: caught strict {f(wrong, False)}, loose {f(wrong, True)} | "
                  f"correct {len(right):2d}: false alarm strict {f(right, False)}, loose {f(right, True)}")
    if a.out:
        a.out.write_text(json.dumps(rows, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
