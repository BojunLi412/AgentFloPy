"""Coverage of the benchmark under the eight views (views.py) against the minimums (targets.py).

    python harness/coverage_report.py [--plan] [--md OUT.md] [--fails-only]

Reads every Agent-FloPy-bench/<set>/tasks.jsonl that exists (bench3, expert, bench4, bench5). bench3 is the
development set; a record with "split": "dev" is development, everything else is held out ("test").
With --plan the planned new tasks (plan.py) are added: whole-benchmark counts get the full quota of each row, the
held-out counts the quota minus the group's dev tasks (worst case). Exit code 1 if any row is below its minimum.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths as P  # noqa: E402
from views import VIEWS, TITLES, APPLICATION, PHYSICS  # noqa: E402
from targets import TARGETS  # noqa: E402
from plan import PLAN  # noqa: E402

SETS = ["bench3", "expert", "bench4", "bench5"]


def load():
    recs = []
    for s in SETS:
        f = P.set_dir(s) / "tasks.jsonl"
        if f.exists():
            for line in f.read_text().splitlines():
                if line.strip():
                    r = json.loads(line)
                    r["_set"] = s
                    r["_test"] = not (s == "bench3" or r.get("split") == "dev")
                    recs.append(r)
    return recs


def count(recs):
    out = {}
    for view, rows in VIEWS.items():
        for row, rule in rows.items():
            if view == "application":
                hit = [r for r in recs if (row in r["application"] if "application" in r else rule(r))]
            else:
                hit = [r for r in recs if rule(r)]
            out[(view, row)] = (len(hit), sum(r["_test"] for r in hit))
    return out


def protected(view, row):
    """Rows that a dev task never counts in (plan.py): their whole quota is held out."""
    return (view == "rare_packages" or (view == "difficulty" and row in "HX")
            or (view == "style" and row in ("hidden_data_problem", "infeasible_request", "needs_clarification", "irregular_domain"))
            or (view == "ability" and row in ("report_data_problem", "recognise_infeasible", "ask_when_missing"))
            or (view == "traps" and row == "data_issue"))


def planned():
    add = {}
    for g in PLAN:
        for k, n in g["rows"].items():
            view, row = k.split(".", 1)
            assert row in VIEWS[view], k
            a, t = add.get((view, row), (0, 0))
            held = n if protected(view, row) else max(0, n - g["dev"])
            add[(view, row)] = (a + n, t + held)
    return add


def label(view, row):
    if view == "application":
        return f"{APPLICATION[row][1]} [{ {'H': 'high', 'M': 'medium', 'S': 'specialised'}[APPLICATION[row][0]] }]"
    if view == "physics":
        return f"{row}: {PHYSICS[row][0]}"
    return row


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--md")
    ap.add_argument("--fails-only", action="store_true")
    a = ap.parse_args()
    recs = load()
    now = count(recs)
    add = planned() if a.plan else {}
    nall, ntest = len(recs), sum(r["_test"] for r in recs)
    pall = sum(g["n"] for g in PLAN) if a.plan else 0
    ptest = sum(g["n"] - g["dev"] for g in PLAN) if a.plan else 0
    L = [f"# Benchmark coverage under eight views", "",
         f"Tasks now: {nall} ({nall - ntest} development, {ntest} held out)."
         + (f" Planned new: {pall} ({pall - ptest} development, {ptest} held out). After the plan: {nall + pall} "
            f"({nall + pall - ntest - ptest} development, {ntest + ptest} held out)." if a.plan else ""), "",
         "Each cell is `whole benchmark / held out`. A row passes when both numbers reach the minimum.", ""]
    fails, summary = 0, []
    for view, rows in VIEWS.items():
        head = "| row | now | minimum |" + (" planned new | after plan |" if a.plan else "") + " status |"
        body, vf, vfnow = [], 0, 0
        for row in rows:
            n = now[(view, row)]
            m = TARGETS[view].get(row, (0, 0))
            p = add.get((view, row), (0, 0))
            after = (n[0] + p[0], n[1] + p[1])
            oknow = n[0] >= m[0] and n[1] >= m[1]
            ok = after[0] >= m[0] and after[1] >= m[1]
            vf += not ok
            vfnow += not oknow
            if a.fails_only and oknow:
                continue
            body.append(f"| {label(view, row)} | {n[0]} / {n[1]} | {m[0]} / {m[1]} |"
                        + (f" +{p[0]} | {after[0]} / {after[1]} |" if a.plan else "")
                        + f" {'ok' if ok else 'BELOW'}{'' if oknow or not a.plan else ' (was below)'} |")
        fails += vf
        summary.append((TITLES[view], len(rows), len(rows) - vfnow, len(rows) - vf))
        L += [f"## {TITLES[view]}", "", head, "|---|---|---|" + ("---|---|" if a.plan else "") + "---|", *body, ""]
    S = ["## Summary", "", "| view | rows | rows passing now |" + (" rows passing after the plan |" if a.plan else ""),
         "|---|---|---|" + ("---|" if a.plan else "")]
    S += [f"| {t} | {n} | {p0} |" + (f" {p1} |" if a.plan else "") for t, n, p0, p1 in summary]
    L = L[:5] + S + [""] + L[5:]
    txt = "\n".join(L) + "\n"
    if a.md:
        Path(a.md).write_text(txt)
    print("\n".join(S))
    print(f"\nrows below minimum{' after the plan' if a.plan else ''}: {fails}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
