"""Report of the v2.7.1 campaign (docs/CAMPAIGN_V271.md): Opus, Sonnet and Haiku with the agent v2.7.1 on all 311
tasks. The 164 held-out tasks and the 147 development tasks are always in separate tables.

    python harness/report_v271.py [--out results/campaign_v271]

Writes <out>.md (aggregate tables) and <out>_dev_runs.json (per-run detail, development tasks only). Held-out results
are aggregate counts only: no task ids and no task content are written or printed for them.

Agreement = the grade against the key as it stands; validity = after the owner-approved adjudications in
docs/reviews/adjudications.json (harness/validity.py). A block's effect is graded by agreement: the answer in the
workspace just before the blocked hook call against the answer before the next call (or at the end).
"""
import argparse
import json
import statistics
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import grade as G  # noqa: E402
import paths as P  # noqa: E402
import pilot_v26_report as PR  # noqa: E402
import validity as V  # noqa: E402

B = Path("/opt/agentflopy")
MODELS = [("Opus 5.5", "opus"), ("Sonnet 5.5", "sonnet55"), ("Haiku 5.5", "haiku55")]
HELD = [("expert", "expert_runs", "Expert tier", "test"), ("bench4", "bench4_runs", "Benchmark 4", "test"),
        ("bench5", "bench5_runs", "New tasks", "test")]
DEV = [("bench3", "bench3_runs", "Benchmark 3", None), ("bench5", "bench5_runs", "New development tasks", "dev")]
TIERS = [("S", "starter"), ("E", "easy"), ("M", "medium"), ("H", "hard"), ("X", "expert")]
STYLES = [("input_files", "uses data files"), ("existing_model", "starts from an existing model"),
          ("irregular_domain", "irregular domain"), ("hidden_issue", "hidden data problem"),
          ("infeasible_request", "infeasible request"), ("needs_clarification", "needs a question")]


def load_tasks(parts):
    T = {}
    for part, root, _, split in parts:
        recs = [json.loads(x) for x in (P.set_dir(part) / "tasks.jsonl").read_text().splitlines() if x.strip()]
        key = json.loads((P.set_dir(part) / "key" / "answers.json").read_text())
        for r in recs:
            if split is None or r.get("split") == split:
                T[(part, r["id"])] = (r, key[r["id"]], B / root)
    return T


def graded(rec, key, ans):
    return isinstance(ans, dict) and bool(G._grade_keys(rec, ans, key["answer"])[0])


def finished(meta):
    """result.json exists and, after a question round, the second session has ended too (run_bench5.question_round
    writes result_round1.json only then; during the second session result.json is still round 1's)."""
    return (meta / "result.json").exists() and (not (meta / "questions.json").exists()
                                                or (meta / "result_round1.json").exists())


def one_run(cond, part, rec, key, root, reg):
    meta, ws = root / "_meta" / cond / rec["id"], root / cond / rec["id"]
    if not finished(meta):
        return {"cond": cond, "task": rec["id"], "done": False}
    r = PR.run_report(cond, rec, key, reg, set_name=part, runs=root)
    calls = [PR.parse_call(d) for d in sorted((meta / "cfg" / "gate_calls").glob("call*"))] \
        if (meta / "cfg" / "gate_calls").is_dir() else []
    blocks = []
    for i, c in enumerate(calls):
        if c["rc"] != 2:
            continue
        nxt = calls[i + 1]["snapshot"] if i + 1 < len(calls) else ws
        blocks.append({"estimate": any(PR.cat_of(f) == "estimate" for f in c["fails"]),
                       "cats": sorted({PR.cat_of(f) for f in c["fails"]} | ({"key"} if c["keys"] else set())),
                       "before": graded(rec, key, PR.load(c["snapshot"] / "answer.json")),
                       "after": graded(rec, key, PR.load(nxt / "answer.json"))})
    est = PR.load(ws / ".finish_gate_estimates.json", {}) or {}
    r["blocks_graded"] = blocks
    r["estimator_cost"] = sum(v.get("cost_usd") or 0 for v in est.values() if isinstance(v, dict))
    r["estimator_runs"] = len(est)
    r["tier"] = rec.get("tier")
    r["features"] = rec.get("features") or []
    r["part"] = part
    return r


def frac(rs, pred):
    return f"{sum(1 for r in rs if pred(r))}/{len(rs)}"


def ok(r, which="agreement"):
    return r.get(which) == "CORRECT"


def tables(T, parts, R):
    """Every table for one task set (held-out or development). R: {model: {(part, id): run}}."""
    L = ["| model | " + " | ".join(f"{lab} ({sum(1 for k in T if k[0] == p and (s is None or T[k][0].get('split') == s))})"
                                   for p, _, lab, s in parts) + f" | all {len(T)} | validity | runs finished |",
         "|---|" + "---|" * (len(parts) + 3)]
    for name, m in MODELS:
        done = {k: r for k, r in R[m].items() if r["done"]}
        cells = []
        for p, _, _, s in parts:
            ks = [k for k in done if k[0] == p and (s is None or T[k][0].get("split") == s)]
            cells.append(frac([done[k] for k in ks], ok))
        val = [r for r in done.values() if r["validity"] != "EXCLUDED"]
        L.append(f"| {name} | " + " | ".join(cells) + f" | **{frac(list(done.values()), ok)}** | "
                 f"{sum(ok(r, 'validity') for r in val)}/{len(val)} | {len(done)}/{len(T)} |")
    tiers = [(t, lab) for t, lab in TIERS if any(v[0].get("tier") == t for v in T.values())]
    L += ["", "By tier (agreement):", "",
          "| model | " + " | ".join(f"{lab} ({sum(1 for v in T.values() if v[0].get('tier') == t)})" for t, lab in tiers) + " |",
          "|---|" + "---|" * len(tiers)]
    for name, m in MODELS:
        done = [r for r in R[m].values() if r["done"]]
        L.append(f"| {name} | " + " | ".join(frac([r for r in done if r["tier"] == t], ok) for t, _ in tiers) + " |")
    rows = [(f, lab) for f, lab in STYLES if any(f in (v[0].get("features") or []) for v in T.values())]
    if rows:
        L += ["", "By task style (agreement):", "", "| style | tasks | " + " | ".join(n for n, _ in MODELS) + " |",
              "|---|---|" + "---|" * len(MODELS)]
        for f, lab in rows:
            n = sum(1 for v in T.values() if f in (v[0].get("features") or []))
            L.append(f"| {lab} | {n} | " + " | ".join(
                frac([r for r in R[m].values() if r["done"] and f in r["features"]], ok) for _, m in MODELS) + " |")
    L += ["", "Finish check (the Stop hook) and how sessions ended:", "",
          "| model | passed at the 1st call | blocked at least once | ended validated | released after 2 blocks | "
          "time limit | other |", "|---|---|---|---|---|---|---|"]
    for name, m in MODELS:
        d = [r for r in R[m].values() if r["done"]]
        L.append(f"| {name} | {frac(d, lambda r: r['first_call_pass'])} | {frac(d, lambda r: r['blocks'] > 0)} | "
                 f"{frac(d, lambda r: r['ending'] == 'validated')} | {frac(d, lambda r: r['ending'].startswith('released'))} | "
                 f"{frac(d, lambda r: r['ending'].startswith('time limit'))} | "
                 f"{frac(d, lambda r: not r['ending'].startswith(('validated', 'released', 'time limit')))} |")
    L += ["", "Effect of each block on the answer (agreement just before the blocked call -> before the next call or at "
          "the end):", "",
          "| model | blocks | wrong -> right | right -> wrong | right, stayed right | wrong, stayed wrong | "
          "estimator blocks | of them right -> wrong | of them wrong -> right |", "|---|---|---|---|---|---|---|---|---|"]
    for name, m in MODELS:
        bl = [b for r in R[m].values() if r["done"] for b in r["blocks_graded"]]
        eb = [b for b in bl if b["estimate"]]
        L.append(f"| {name} | {len(bl)} | {sum(not b['before'] and b['after'] for b in bl)} | "
                 f"{sum(b['before'] and not b['after'] for b in bl)} | {sum(b['before'] and b['after'] for b in bl)} | "
                 f"{sum(not b['before'] and not b['after'] for b in bl)} | {len(eb)} | "
                 f"{sum(b['before'] and not b['after'] for b in eb)} | {sum(not b['before'] and b['after'] for b in eb)} |")
    cats = Counter((m, c) for _, m in MODELS for r in R[m].values() if r["done"] for b in r["blocks_graded"] for c in b["cats"])
    if cats:
        L += ["", "Blocked calls by check (a call can block on several checks):", "",
              "| check | " + " | ".join(n for n, _ in MODELS) + " |", "|---|" + "---|" * len(MODELS)]
        for c in sorted({c for _, c in cats}):
            L.append(f"| {c} | " + " | ".join(str(cats[(m, c)]) for _, m in MODELS) + " |")
    L += ["", "Time and cost per run (finished runs):", "",
          "| model | median minutes | max minutes | mean turns | mean cost $ (solver) | estimator $ total | total $ |",
          "|---|---|---|---|---|---|---|"]
    for name, m in MODELS:
        d = [r for r in R[m].values() if r["done"]]
        if not d:
            L.append(f"| {name} | - | - | - | - | - | - |")
            continue
        sc, ec = sum(r["cost"] or 0 for r in d), sum(r["estimator_cost"] for r in d)
        L.append(f"| {name} | {statistics.median(r['minutes'] for r in d):.1f} | {max(r['minutes'] for r in d):.1f} | "
                 f"{statistics.mean(r['turns'] or 0 for r in d):.0f} | {sc / len(d):.2f} | {ec:.2f} | {sc + ec:.2f} |")
    return L


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(P.ROOT / "results" / "campaign_v271"))
    a = ap.parse_args()
    reg = V.register()
    TH, TD = load_tasks(HELD), load_tasks(DEV)
    RH = {m: {k: one_run(f"{m}_v271", k[0], r, key, root, reg) for k, (r, key, root) in TH.items()} for _, m in MODELS}
    RD = {m: {k: one_run(f"{m}_v271", k[0], r, key, root, reg) for k, (r, key, root) in TD.items()} for _, m in MODELS}
    left = sum(not r["done"] for R in (RH, RD) for m in R for r in R[m].values())
    L = [f"# Agent v2.7.1 on all {len(TH) + len(TD)} tasks: {len(TH)} held-out + {len(TD)} development", "",
         "One run per task and model; agent v2.7.1 (tag a09e8d5) with its finish check, Claude Code 2.1.296, one harness "
         "and task header for every set, 120 minutes per task. Plan: docs/CAMPAIGN_V271.md.", "",
         f"The {len(TH)} held-out tasks were never used to build or tune the agent: they are the test. The {len(TD)} "
         "development tasks were used to improve it, so their scores are not an unbiased test and stay in their own tables.",
         "", "Agreement: the answer matches the key as it stands. Validity: after the owner-approved adjudications of "
         "disputed references (docs/VALIDITY.md); tasks left undetermined there are not counted.", ""]
    if left:
        L += [f"**Partial: {left} of {3 * (len(TH) + len(TD))} runs are not finished yet.**", ""]
    L += ["## Summary (agreement)", "", f"| model | held-out ({len(TH)}) | development ({len(TD)}) |", "|---|---|---|"]
    for name, m in MODELS:
        h = [r for r in RH[m].values() if r["done"]]
        d = [r for r in RD[m].values() if r["done"]]
        L.append(f"| {name} | **{frac(h, ok)}** | {frac(d, ok)} |")
    L += ["", f"## Part 1. Held-out tasks ({len(TH)}): the test", ""] + tables(TH, HELD, RH)
    L += ["", f"## Part 2. Development tasks ({len(TD)}): the practice set (not an unbiased test)", ""] + tables(TD, DEV, RD)
    L += ["", "## Notes", "",
          "- Each cell is a single run. Earlier repeat runs showed a few tasks per part flip between two runs of the same "
          "model, so differences of a few tasks between models need repeats before they are interpreted.",
          "- A run cut off at 120 minutes is graded on the answer.json it left (harness/grade.py, as in earlier campaigns): "
          "a provisional answer written before the cutoff can count as right.",
          "- This campaign has no comparison arm (no-toolkit model, older agent); comparisons with earlier campaigns would "
          "mix Claude Code builds, dates and toolkit versions, so they are not made here."]
    txt = "\n".join(L) + "\n"
    Path(a.out + ".md").write_text(txt)
    Path(a.out + "_dev_runs.json").write_text(json.dumps(
        [{k: v for k, v in r.items() if k != "items"} for m in RD for r in RD[m].values() if r["done"]], indent=1, default=str))
    print(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())
