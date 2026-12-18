"""Compare benchmark-3 conditions: accuracy by tier and label, cost and time, and the tasks where they differ.

    python harness/report.py COND [COND ...] [--split test] [--only-finished] [--md out.md]

Grades each condition with grade.py (RUNS/<cond>), reads cost / turns / time from RUNS/_meta/<cond>/<id>/.
--only-finished: restrict every table to tasks finished (result.json present) in ALL listed conditions,
so partial runs are compared on the same tasks.
"""
from __future__ import annotations

import argparse
import collections
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths as P  # noqa: E402
sys.path.insert(0, str(HERE))
import grade as G  # noqa: E402

RUNS = Path("/opt/agentflopy/bench3_runs")
LABELS = ("models", "category", "packages", "output", "trap_types", "features")


def meta(cond, tid):
    m = RUNS / "_meta" / cond / tid
    r = json.loads((m / "result.json").read_text()) if (m / "result.json").exists() else None
    t = json.loads((m / "time.json").read_text()) if (m / "time.json").exists() else {}
    return r, t


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("conds", nargs="+")
    ap.add_argument("--split", default="test")
    ap.add_argument("--only-finished", action="store_true")
    ap.add_argument("--md", type=Path)
    ap.add_argument("--tasks", type=Path, default=P.set_dir("bench3") / "tasks.jsonl", help="e.g. tasks/heldout_expert_24/tasks.jsonl")
    ap.add_argument("--key", type=Path, default=P.set_dir("bench3") / "key" / "answers.json", help="e.g. tasks/heldout_expert_24/key/answers.json")
    ap.add_argument("--runs-root", type=Path, default=RUNS, help="e.g. .../expert_runs")
    a = ap.parse_args()
    globals()["RUNS"] = a.runs_root
    recs = [json.loads(x) for x in a.tasks.read_text().splitlines() if x.strip()]
    recs = [r for r in recs if a.split == "all" or r["split"] == a.split]
    key = json.loads(a.key.read_text())
    res = {c: {} for c in a.conds}
    for c in a.conds:
        for r in recs:
            m, t = meta(c, r["id"])
            if m is None:
                continue
            g = G.grade_task(r, key[r["id"]], RUNS / c / r["id"], RUNS / "_meta" / c / r["id"])
            res[c][r["id"]] = {"ok": g["status"] == "CORRECT", "status": g["status"], "g": g,
                               "cost": float(m.get("total_cost_usd") or 0), "turns": m.get("num_turns") or 0,
                               "min": t.get("seconds", 0) / 60}
    ids = [r["id"] for r in recs if (not a.only_finished) or all(r["id"] in res[c] for c in a.conds)]
    byid = {r["id"]: r for r in recs}
    out = []
    p = out.append
    p(f"# Benchmark 3: {', '.join(a.conds)} ({a.split} split, {len(ids)} tasks"
      + (", finished in all conditions" if a.only_finished else "") + ")\n")
    p("| tier | n | " + " | ".join(a.conds) + " |")
    p("|---|---|" + "---|" * len(a.conds))
    for tier in ("S", "E", "M", "H", "X", "all"):
        tid = [i for i in ids if tier == "all" or byid[i]["tier"] == tier]
        if not tid:
            continue
        cells = [f"{sum(res[c].get(i, {}).get('ok', False) for i in tid)}/{len(tid)}" for c in a.conds]
        p(f"| {tier} | {len(tid)} | " + " | ".join(cells) + " |")
    # benchmark 5: the three special task styles, and what the grader scores next to the numbers
    for feat, name in (("hidden_issue", "hidden data problem"), ("infeasible_request", "infeasible request"),
                       ("needs_clarification", "needs a question")):
        tid = [i for i in ids if feat in (byid[i].get("features") or [])]
        if tid:
            cells = [f"{sum(res[c].get(i, {}).get('ok', False) for i in tid)}/{len(tid)}" for c in a.conds]
            p(f"| style: {name} | {len(tid)} | " + " | ".join(cells) + " |")
    with_issues = [i for i in ids if any("issues" in res[c].get(i, {}).get("g", {}) for c in a.conds)]
    if with_issues:
        cells = []
        for c in a.conds:
            g = [res[c][i]["g"]["issues"] for i in with_issues if "issues" in res[c].get(i, {}).get("g", {})]
            cells.append(f"{sum(x['found'] for x in g)}/{sum(x['expected'] for x in g)}")
        p(f"| expected issues reported (not part of correct/wrong) | {len(with_issues)} | " + " | ".join(cells) + " |")
    ask = [i for i in ids if "needs_clarification" in (byid[i].get("features") or [])]
    if any(res[c].get(i, {}).get("g", {}).get("asked") for c in a.conds for i in ids):
        cells = [f"{sum(bool(res[c].get(i, {}).get('g', {}).get('asked')) for i in ask)}/{len(ask)} needed, "
                 f"{sum(bool(res[c].get(i, {}).get('g', {}).get('asked')) for i in ids if i not in ask)} not needed"
                 for c in a.conds]
        p(f"| question round used | {len(ask)} | " + " | ".join(cells) + " |")
    p("\n| per task (finished) | " + " | ".join(a.conds) + " |")
    p("|---|" + "---|" * len(a.conds))
    for what, f in (("mean cost $", lambda v: v["cost"]), ("mean turns", lambda v: v["turns"]),
                    ("mean minutes", lambda v: v["min"])):
        cells = []
        for c in a.conds:
            v = [f(res[c][i]) for i in ids if i in res[c]]
            cells.append(f"{sum(v) / len(v):.2f}" if v else "-")
        p(f"| {what} | " + " | ".join(cells) + " |")
    for lab in LABELS:
        cnt = collections.defaultdict(list)
        for i in ids:
            for v in byid[i][lab]:
                cnt[v].append(i)
        rows = [(v, tids) for v, tids in sorted(cnt.items(), key=lambda kv: -len(kv[1])) if len(tids) >= 3]
        if not rows:
            continue
        p(f"\n**{lab}** (values with >= 3 tasks)\n")
        p(f"| {lab} | n | " + " | ".join(a.conds) + " |")
        p("|---|---|" + "---|" * len(a.conds))
        for v, tids in rows:
            p(f"| {v} | {len(tids)} | " + " | ".join(
                f"{sum(res[c].get(i, {}).get('ok', False) for i in tids)}" for c in a.conds) + " |")
    p("\n**Tasks where the conditions differ**\n")
    p("| task | " + " | ".join(a.conds) + " |")
    p("|---|" + "---|" * len(a.conds))
    for i in ids:
        st = [res[c].get(i, {}).get("status", "-") for c in a.conds]
        if len({s == "CORRECT" for s in st}) > 1:
            p(f"| {i} | " + " | ".join(st) + " |")
    txt = "\n".join(out) + "\n"
    print(txt)
    if a.md:
        a.md.write_text(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())
