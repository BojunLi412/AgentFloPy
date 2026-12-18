"""Measure the judge model that decides whether a solver's question asks for a task's missing value.

    python harness/judge_check.py [--n 12] [--jobs 4]

Input: tasks/coverage_94/review/judge_check/wordings.json, collected from the builders' and reviewers' keyword tests:
    {"<id>": {"about": "...", "answer": "...", "keywords": [[...], ...], "right": ["question", ...], "unrelated": ["question", ...]}}
For each task up to --n right wordings and --n unrelated ones are drawn (fixed seed) and judged exactly as in a run
(run_bench5.judge_asks). The keyword result is computed for the same wordings. Prints counts only; the judged
questions are saved in tasks/coverage_94/review/judge_check/results.json (task content: owner only).
"""
from __future__ import annotations

import argparse
import json
import random
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths as P  # noqa: E402
import grade as G  # noqa: E402
import run_bench5 as R5  # noqa: E402

D = P.set_dir("bench5") / "review" / "judge_check"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=12)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    W = json.loads((D / "wordings.json").read_text())
    rng = random.Random(a.seed)
    jobs = []
    for tid, w in sorted(W.items()):
        for kind in ("right", "unrelated"):
            qs = list(dict.fromkeys(w[kind]))
            for q in rng.sample(qs, min(a.n, len(qs))):
                jobs.append((tid, kind, q))

    def one(j):
        tid, kind, q = j
        w = W[tid]
        return {"id": tid, "kind": kind, "question": q, "judge": R5.judge_asks(w["about"] + " (" + w["answer"] + ")", q),
                "keywords": G._matches(q, w["keywords"])}

    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(one, jobs))
    (D / f"results_seed{a.seed}.json").write_text(json.dumps(res, indent=1))
    print(f"{'task':8s} | right wordings matched: judge  keywords  either | unrelated wordings matched: judge  keywords  either | judge calls failed")
    tot = [0] * 9
    for tid in sorted(W):
        r = [x for x in res if x["id"] == tid and x["kind"] == "right"]
        u = [x for x in res if x["id"] == tid and x["kind"] == "unrelated"]
        fail = sum(x["judge"] is None for x in r + u)
        row = [sum(x["judge"] is True for x in r), sum(x["keywords"] for x in r), sum(x["judge"] is True or x["keywords"] for x in r), len(r),
               sum(x["judge"] is True for x in u), sum(x["keywords"] for x in u), sum(x["judge"] is True or x["keywords"] for x in u), len(u), fail]
        print(f"{tid:8s} | {row[0]:>2}/{row[3]:<2}  {row[1]:>2}/{row[3]:<2}  {row[2]:>2}/{row[3]:<2} | "
              f"{row[4]:>2}/{row[7]:<2}  {row[5]:>2}/{row[7]:<2}  {row[6]:>2}/{row[7]:<2} | {fail}")
        tot = [x + y for x, y in zip(tot, row)]
    print(f"{'ALL':8s} | {tot[0]}/{tot[3]}  {tot[1]}/{tot[3]}  {tot[2]}/{tot[3]} | {tot[4]}/{tot[7]}  {tot[5]}/{tot[7]}  {tot[6]}/{tot[7]} | {tot[8]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
