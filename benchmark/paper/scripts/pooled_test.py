"""Overall comparison of the full agent with the bare LLM over the three LLMs together (aggregates only).

    python paper/scripts/pooled_test.py        -> paper/data/pooled_comparison.json

For every task: a = number of LLMs (0..3) that solved it with the agent, b = number that solved it without.
The test is by task (the same task is not counted three times as if its runs were independent): exact two-sided
sign test on the tasks with a != b. Scopes: held-out, development, published models, and all tasks together.
Runs and grading as in collect_results.py (ablation arms 1 and 4, corrected keys; first runs only).
"""
import collections
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from math import comb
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


def sign_p(k, n):
    """Exact two-sided sign test: k of n discordant tasks favour one side."""
    if n == 0:
        return 1.0
    tail = sum(comb(n, i) for i in range(0, min(k, n - k) + 1)) / 2 ** n
    return min(1.0, 2 * tail)


def summary(tasks):
    """tasks: {task: {(model, arm): right}} with all six runs counted."""
    a = {t: sum(v[(m, "full")] for m in MODELS) for t, v in tasks.items()}
    b = {t: sum(v[(m, "bare")] for m in MODELS) for t, v in tasks.items()}
    up = sum(a[t] > b[t] for t in tasks)
    down = sum(a[t] < b[t] for t in tasks)
    n = len(tasks)
    return {"tasks": n, "runs_per_arm": 3 * n, "agent_right": sum(a.values()), "bare_right": sum(b.values()),
            "agent_pct": round(100 * sum(a.values()) / (3 * n), 1), "bare_pct": round(100 * sum(b.values()) / (3 * n), 1),
            "failures_bare_to_agent": [3 * n - sum(b.values()), 3 * n - sum(a.values())],
            "tasks_agent_better": up, "tasks_bare_better": down, "tasks_equal": n - up - down,
            "sign_test_p": sign_p(up, up + down),
            "solved_by_all_three": {"agent": sum(v == 3 for v in a.values()), "bare": sum(v == 3 for v in b.values())},
            "solved_by_none": {"agent": sum(v == 0 for v in a.values()), "bare": sum(v == 0 for v in b.values())}}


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
        return role(s, rec), f"{s}:{rec['id']}", m, arm, st

    by = collections.defaultdict(lambda: collections.defaultdict(dict))
    with ThreadPoolExecutor(8) as ex:
        for ro, t, m, arm, st in ex.map(one, jobs):
            by[ro][t][(m, arm)] = st
    scopes = {}
    for ro, tasks in by.items():
        scopes[ro] = {t: {k: st == "CORRECT" for k, st in v.items()} for t, v in tasks.items()
                      if len(v) == 6 and not any(st in ("EXCLUDED", "NOT_RUN") for st in v.values())}
    pub = collections.defaultdict(dict)
    for r in json.loads((ROOT / "results" / "real_pilot_runs.json").read_text()):
        m, arm = r["cond"].split("_real_")
        pub[r["task"]][(m, arm)] = r["status"] == "CORRECT"
    scopes["published"] = {f"real:{t}": v for t, v in pub.items() if len(v) == 6}
    scopes["all"] = {**scopes["held-out"], **scopes["development"], **scopes["published"]}
    out = {k: summary(scopes[k]) for k in ("held-out", "development", "published", "all")}
    (ROOT / "paper" / "data" / "pooled_comparison.json").write_text(json.dumps(out, indent=1))
    for k, v in out.items():
        print(k, json.dumps(v))


if __name__ == "__main__":
    main()
