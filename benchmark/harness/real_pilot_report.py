"""Report of the pilots on the published-model tasks (tasks/published_models; runs in real_runs): the full agent v2.7.1
against the bare model, one run per task and model. The truth of every graded value is USGS's.

    python harness/real_pilot_report.py [--out results/real_pilot]

Writes <out>.md and <out>_runs.json. The first set (groups GM, NV; run 2026-11-11) and the harder set (groups BS, MK,
PV; run from 2026-11-12) are shown in separate parts. These tasks are a case study known to the developer (not a
blind held-out set), so results are shown per task. Status as harness/grade.py: CORRECT = every graded value within
tolerance, MODFLOW 6 ran in the workspace and the answer was read from its output.
"""
import argparse
import json
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import grade as G  # noqa: E402
import paths as P  # noqa: E402
import pilot_v26_report as PR  # noqa: E402
import verify_ablation as VA  # noqa: E402

RUNS = P.runs_dir("real")
SRC = P.set_dir("real")
MODELS = [("Opus 5.5", "opus"), ("Sonnet 5.5", "sonnet55"), ("Haiku 5.5", "haiku55")]
ARMS = [("full agent", "full"), ("bare", "bare")]
SETS = [("first", "First set: make the published model run and read its results (Great Miami, Neversink-Rondout)",
         {"GM", "NV"}, {"PNV03"}, "pilot_notes.md"),
        ("harder", "Harder set: build a scenario in the published model (Big Sioux, Mekong, Paradox Valley)",
         {"BS", "MK", "PV"}, set(), "pilot_notes_harder.md")]
ABOUT = {"PGM01": "run on the installed version; water budget", "PGM02": "calibration fit at 124 wells",
         "PGM03": "pumping scenario: river exchange and drawdown", "PGM04": "particle travel times (PRT for MODPATH)",
         "PNV01": "run on the installed version; gage base flow, budget", "PNV02": "calibration objective function",
         "PNV03": "particle capture by supply wells (PRT for MODPATH)",
         "PBS01": "new well at map coordinates, 450 gal/min: capture over 30 years",
         "PBS02": "another new well at 900 and 112.5 gal/min: capture over 30 years",
         "PBS03": "eventual capture of a new well at four locations (steady state)",
         "PBS04": "a third new well, 450 gal/min: capture over 30 years",
         "PMK01": "build the drier-climate scenario: heads, stream leakage, river outflow",
         "PMK02": "same scenario: ocean inflow, evapotranspiration, area of decline",
         "PPV01": "scenario 4, no irrigation-return recharge from 2021: salt to streams and to evapotranspiration",
         "PPV02": "scenario 2, brine extraction of 630 m3/d from six wells in 2021-2025: salt withdrawn, salt to streams",
         "PPV03": "scenario 5, five-year drought from December 2020: salt to streams, river salt and flow",
         "PPV04": "constant brine inflow from the breccia over the 33-year history: mean salt fluxes"}


def one(cond, rec, key):
    tid = rec["id"]
    meta, ws = RUNS / "_meta" / cond / tid, RUNS / cond / tid
    r = {"cond": cond, "task": tid, "done": VA.valid(meta)}
    if not r["done"]:
        return r
    res, tm = PR.load(meta / "result.json", {}) or {}, PR.load(meta / "time.json", {}) or {}
    g = G.grade_task(rec, key, ws, meta)
    gd = meta / "cfg" / "gate_calls"
    calls = [PR.parse_call(d) for d in sorted(gd.glob("call*"))] if gd.is_dir() else []
    minutes = (tm.get("seconds") or 0) / 60
    ans = PR.load(ws / "answer.json", {}) or {}
    r.update(status=g["status"], keys_ok=sum(bool(v.get("pass")) for v in g.get("keys", {}).values()), keys_n=len(rec["keys"]),
             key_detail={k: {"got": v.get("got"), "ref": v.get("ref"), "pass": bool(v.get("pass")),
                             "err_over_tol": (None if v.get("err") is None else round(v["err"] / v["tol"][1], 3))}
                         for k, v in g.get("keys", {}).items()},
             mf6_ran=g.get("mf6_ran"), reads_output=g.get("reads_output"), minutes=round(minutes, 1),
             cost=res.get("total_cost_usd") or 0.0, turns=res.get("num_turns"),
             timeout=minutes >= 119.9 or "TIMEOUT" in (str(res.get("result") or "") + str(res.get("error") or "")),
             error_other=bool(res.get("is_error")) and minutes < 119.9, hook_calls=len(calls),
             blocks=sum(c["rc"] == 2 for c in calls), released=bool(calls) and calls[-1]["released"],
             asked=(meta / "questions.json").exists(), verified=ans.get("verified") if isinstance(ans, dict) else None,
             issues=[str(x)[:300] for x in ans.get("issues", [])] if isinstance(ans, dict) and isinstance(ans.get("issues"), list) else [])
    return r


def part(D, recs, uncertain, conds):
    ids = [r["id"] for r in recs]
    core = [t for t in ids if t not in uncertain]

    def right(cond, tasks):
        rs = [D[(cond, t)] for t in tasks if D[(cond, t)]["done"]]
        return f"{sum(x['status'] == 'CORRECT' for x in rs)}/{len(rs)}"

    head = f"| model | arm | all {len(ids)} tasks | " + (f"without {', '.join(sorted(uncertain))} ({len(core)}) | " if uncertain else "") + "graded values right |"
    L = ["### Tasks right", "", head, "|---|---|---|" + ("---|" if uncertain else "") + "---|"]
    for mn, m in MODELS:
        for an, arm in ARMS:
            c = f"{m}_real_{arm}"
            rs = [D[(c, t)] for t in ids if D[(c, t)]["done"]]
            L.append(f"| {mn} | {an} | {right(c, ids)} | " + (f"{right(c, core)} | " if uncertain else "")
                     + f"{sum(x['keys_ok'] for x in rs)}/{sum(x['keys_n'] for x in rs)} |")
    L += ["", "### Per task (status; graded values right of all)", "", "| task | what it asks | " + " | ".join(n for n, _ in conds) + " |",
          "|---|---|" + "---|" * len(conds)]
    for t in ids:
        cells = []
        for _, c in conds:
            x = D[(c, t)]
            cells.append("-" if not x["done"] else f"{x['status']} ({x['keys_ok']}/{x['keys_n']})" + (" T" if x["timeout"] else ""))
        L.append(f"| {t} | {ABOUT.get(t, '')} | " + " | ".join(cells) + " |")
    L += ["", "T = stopped at the 120-minute limit (graded on the answer it left).", "", "### Time, cost and the finish check", "",
          "| model | arm | median minutes | total $ | runs at the time limit | runs blocked by the finish check | released after 2 blocks | asked a question |",
          "|---|---|---|---|---|---|---|---|"]
    for mn, m in MODELS:
        for an, arm in ARMS:
            rs = [D[(f"{m}_real_{arm}", t)] for t in ids if D[(f"{m}_real_{arm}", t)]["done"]]
            if not rs:
                continue
            L.append(f"| {mn} | {an} | {statistics.median(x['minutes'] for x in rs):.1f} | {sum(x['cost'] for x in rs):.2f} | "
                     f"{sum(x['timeout'] for x in rs)} | {sum(x['blocks'] > 0 for x in rs)} | {sum(x['released'] for x in rs)} | "
                     f"{sum(x['asked'] for x in rs)} |")
    L += ["", "### Graded values missed (answer against USGS's value; error as a multiple of the tolerance)", ""]
    n = 0
    for t in ids:
        for name, c in conds:
            x = D[(c, t)]
            if not x["done"]:
                continue
            bad = {k: v for k, v in x["key_detail"].items() if not v["pass"]}
            if bad or x["status"] != "CORRECT":
                n += 1
                det = "; ".join(f"`{k}` {v['got']} vs {v['ref']}" + (f" ({v['err_over_tol']} x tol)" if v["err_over_tol"] is not None else " (no number)")
                                for k, v in bad.items())
                if x["status"] == "MISSING":
                    det, extra = "no answer.json" + (" (stopped at the 120-minute limit)" if x["timeout"] else ""), ""
                else:
                    extra = "" if x["status"] in ("CORRECT", "WRONG") else f" [status {x['status']}: MODFLOW ran {x['mf6_ran']}, output read {x['reads_output']}]"
                L.append(f"- {t}, {name}: {det or 'all values within tolerance'}{extra}")
    if not n:
        L.append("None.")
    cost = sum(D[(c, t)].get("cost", 0) for _, c in conds for t in ids if D[(c, t)]["done"])
    L += ["", f"Cost of these runs: ${cost:.2f} (Claude Code's reported cost)."]
    return L


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(P.ROOT / "results" / "real_pilot"))
    a = ap.parse_args()
    recs = [json.loads(x) for x in (SRC / "tasks.jsonl").read_text().splitlines() if x.strip()]
    key = json.loads((SRC / "key" / "answers.json").read_text())
    D = {(f"{m}_real_{arm}", r["id"]): one(f"{m}_real_{arm}", r, key[r["id"]]) for _, m in MODELS for _, arm in ARMS for r in recs}
    missing = sum(not x["done"] for x in D.values())
    conds = [(f"{mn}, {an}", f"{m}_real_{arm}") for mn, m in MODELS for an, arm in ARMS]
    L = [f"# Pilots on published USGS models: {len(recs)} tasks, agent v2.7.1 against the bare model", "",
         "Published MODFLOW 6 models with USGS data releases. The solver gets the published input files unchanged and "
         "must report values whose truth is USGS's own number (archive output or report). One run per task, model and "
         "arm; full agent = v2.7.1 as in the ablation's full arm; Claude Code 2.1.296; 120 minutes per task. Rules: "
         "tasks/published_models/DESIGN.md; the owner accepted decisions D1-D7 (first set, 2026-11-11) and E1-E8 (harder "
         "set, 2026-11-12) before the runs.", "",
         "This is a case study, not a blind test: the tasks were built by the developer's session, which knows the "
         "models. A handful of tasks with one run each cannot separate the arms statistically.", ""]
    if missing:
        L += [f"**Partial: {missing} of {len(D)} runs have no valid result yet.**", ""]
    for name, title, groups, uncertain, notes in SETS:
        rs = [r for r in recs if r.get("group") in groups]
        if not rs:
            continue
        L += [f"## {title}", ""] + part(D, rs, uncertain, conds)
        nf = SRC / "build" / notes          # the hand-written reading of the runs
        if nf.exists():             # its "## " headings become sub-headings of this part
            L += ["", ("\n" + nf.read_text().rstrip()).replace("\n## ", "\n### ").lstrip("\n")]
        L.append("")
    L += [f"Total cost of all pilot runs: ${sum(x.get('cost', 0) for x in D.values() if x['done']):.2f}."]
    txt = "\n".join(L) + "\n"
    Path(a.out + ".md").write_text(txt)
    Path(a.out + "_runs.json").write_text(json.dumps([x for x in D.values() if x["done"]], indent=1, default=str))
    print(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())
