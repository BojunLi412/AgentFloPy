"""Aggregates for the paper's result figures (no answer values, no task content).

    python paper/scripts/collect_results.py        -> paper/data/results_by_group.json

Full agent (ablation arm 1) against the bare model (arm 4), three LLMs, every task of the 311-task benchmark, graded
with harness/grade.py on the keys as corrected on 2026-11-10; counts by role (held-out / development), benchmark part
and difficulty tier. The published-model tasks are taken from results/real_pilot_runs.json.
"""
import collections
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "harness"))
import grade as G  # noqa: E402
import paths as P  # noqa: E402

MODELS = ["opus", "sonnet55", "haiku55"]
ARMS = {"full": "abl_full", "bare": "abl_bare"}
SETS = ["bench3", "expert", "bench4", "bench5"]


def role(s, rec):
    return "held-out" if s in ("expert", "bench4") or (s == "bench5" and rec.get("split") != "dev") else "development"


def main():
    jobs = []
    for s in SETS:
        S, R = P.set_dir(s), P.runs_dir(s)
        recs = [json.loads(x) for x in (S / "tasks.jsonl").read_text().splitlines() if x.strip()]
        key = json.loads((S / "key" / "answers.json").read_text())
        for m in MODELS:
            for arm, suffix in ARMS.items():
                c = f"{m}_{suffix}"
                for rec in recs:
                    jobs.append((s, m, arm, rec, key[rec["id"]], R / c / rec["id"], R / "_meta" / c / rec["id"]))

    def one(j):
        s, m, arm, rec, k, ws, meta = j
        st = G.grade_task(rec, k, ws, meta)["status"] if (meta / "result.json").exists() else "NOT_RUN"
        return s, m, arm, role(s, rec), rec["tier"], st

    agg = collections.defaultdict(lambda: [0, 0])          # right, counted
    with ThreadPoolExecutor(8) as ex:
        for s, m, arm, ro, tier, st in ex.map(one, jobs):
            if st in ("EXCLUDED", "NOT_RUN"):
                continue
            for k in ((m, arm, ro, "all", "all"), (m, arm, ro, "tier", tier), (m, arm, ro, "set", s)):
                agg[k][1] += 1
                agg[k][0] += st == "CORRECT"
    out = [{"model": k[0], "arm": k[1], "role": k[2], "by": k[3], "group": k[4], "right": v[0], "n": v[1]}
           for k, v in sorted(agg.items())]
    pub = json.loads((ROOT / "results" / "real_pilot_runs.json").read_text())
    for m in MODELS:
        for arm in ("full", "bare"):
            rows = [r for r in pub if r["cond"] == f"{m}_real_{arm}"]
            out.append({"model": m, "arm": arm, "role": "published", "by": "all", "group": "all",
                        "right": sum(r["status"] == "CORRECT" for r in rows), "n": len(rows)})
    (ROOT / "paper" / "data" / "results_by_group.json").write_text(json.dumps(out, indent=1))
    for r in out:
        if r["by"] == "all":
            print(r)


if __name__ == "__main__":
    main()
