"""Example 3 (Paradox Valley, task PPV03, the five-year drought): collect what the text and the figure need.

    python paper/scripts/example3_extract.py

Reads (nothing is rerun here)
  - the task record and key                  tasks/published_models/drafts/PV (records.json, keys.json)
  - the reference rerun on MODFLOW 6.8.1     real_runs/_paper_work/example3   (paper/scripts/example3_rerun.py)
  - USGS's archived output                   the data-release zip: output.scen5 and output.scen1, the three
                                             files the task's truth script reads (TransportBudget.csv,
                                             near_Bedrock_conc.csv, Dolores.csv)
  - the pilot runs                           results/real_pilot_runs.json, real_runs/<condition>/PPV03 and the
                                             session transcripts under real_runs/_meta/<condition>/PPV03
Writes
  - paper/data/example3_drought.json         facts for the text (request, drought input, keys, runs, the two Opus sessions)
  - paper/data/example3_series.json          monthly model output of the runs, for the figure
"""
from __future__ import annotations

import datetime as dt
import glob
import io
import json
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SET = ROOT / "tasks" / "published_models"
RUNS = ROOT.parent / "real_runs"
WORK = RUNS / "_paper_work" / "example3"
ZIP = ROOT.parent / "realcase" / "downloads" / "paradox" / "model_files.zip"
OUT = ROOT / "paper" / "data"
T0 = dt.date(1987, 10, 1)
TASK = "PPV03"
KEYS = [("tds_to_streams_kg_per_d", "kg/d"), ("tds_to_et_kg_per_d", "kg/d"), ("change_tds_to_streams_pct", "%"),
        ("river_tds_near_bedrock_mg_per_l", "mg/L"), ("river_flow_near_bedrock_m3_per_d", "m3/d")]
LLMS = {"opus": "Opus 5.5", "sonnet55": "Sonnet 5.5", "haiku55": "Haiku 5.5"}


def day(y, m, d):
    return (dt.date(y, m, d) - T0).days


def date_of(t):
    return str(T0 + dt.timedelta(days=float(t)))


def up(d):
    d.columns = [c.strip().upper() for c in d.columns]
    return d


def series_from(T, C, D, F=None):
    """monthly model output of one run (one row per time step), unrounded"""
    s = {"time_d": T["TIME"].tolist(),
         "flow_upstream_gage_m3_d": (-D["BEDROCK_Q"]).tolist(),          # outflow of SFR reach 9
         "to_streams_kg_d": (T["SFT(STREAMS)_OUT"] - T["SFT(STREAMS)_IN"]).tolist(),
         "to_et_kg_d": T["EVTA(SSM_EVT-1)_OUT"].tolist(),
         "streams_to_groundwater_tds_kg_d": T["SFT(STREAMS)_IN"].tolist(),
         "river_tds_mg_l": (1000.0 * C.iloc[:, 1]).tolist(),               # model unit kg/m3
         "river_flow_m3_d": D["DOWN_Q"].tolist()}                          # inflow to SFR reach 124
    assert np.allclose(T["TIME"], C["TIME"]) and np.allclose(T["TIME"], D["TIME"])
    if F is not None:
        s["recharge_precipitation_m3_d"] = F["RCHA(PRECIP)_IN"].tolist()
        s["recharge_irrigation_m3_d"] = F["RCHA(IRRIG)_IN"].tolist()
        s["creek_loss_to_aquifer_m3_d"] = D["WEST_PARADOX"].tolist()       # SFR-aquifer flow, West Paradox Creek
        s["et_water_m3_d"] = F["EVTA(EVT-1)_OUT"].tolist()
        s["groundwater_to_streams_water_net_m3_d"] = (F["SFR(STREAMS)_OUT"] - F["SFR(STREAMS)_IN"]).tolist()
    return s


def run_series(folder: Path):
    r = lambda n: up(pd.read_csv(folder / n))
    return series_from(r("S1Tbudget.csv"), r("near_Bedrock_conc.csv"), r("Dolores.csv"), r("S1FlowBudget.csv"))


def usgs_series(run):
    z = zipfile.ZipFile(ZIP)
    r = lambda n: up(pd.read_csv(io.BytesIO(z.read(f"model_files/output/output.{run}/{n}"))))
    return series_from(r("TransportBudget.csv"), r("near_Bedrock_conc.csv"), r("Dolores.csv"))


def mean60(s, key):
    """arithmetic mean of the 60 monthly values January 2021 - December 2025 (stress periods 441-500)"""
    t, v = np.array(s["time_d"]), np.array(s[key])
    m = (t > day(2021, 1, 1) + 0.5) & (t <= day(2026, 1, 1) + 1e-6)
    assert m.sum() == 60
    return float(v[m].mean())


def five(pair):
    """the five requested values from the two runs of one source"""
    s1, s5 = pair["scenario1"], pair["drought"]
    a, b = mean60(s5, "to_streams_kg_d"), mean60(s1, "to_streams_kg_d")
    return {"tds_to_streams_kg_per_d": a, "tds_to_et_kg_per_d": mean60(s5, "to_et_kg_d"),
            "change_tds_to_streams_pct": 100.0 * (a - b) / b,
            "river_tds_near_bedrock_mg_per_l": mean60(s5, "river_tds_mg_l"),
            "river_flow_near_bedrock_m3_per_d": mean60(s5, "river_flow_m3_d")}


def read_ts(path: Path):
    """records of a one-column MF6 time-series file"""
    txt = path.read_text()
    body = re.search(r"(?is)BEGIN\s+TIMESERIES(.*?)END\s+TIMESERIES", txt).group(1)
    rec = [ln.split() for ln in body.splitlines() if ln.strip() and not ln.strip().startswith("#")]
    return [(float(a), float(b)) for a, b in rec]


def transcript(cond):
    p = glob.glob(str(RUNS / "_meta" / cond / TASK / "cfg" / "projects" / "*" / "*.jsonl"))
    assert len(p) == 1, p
    ev = [json.loads(ln) for ln in open(p[0])]
    ts = [dt.datetime.fromisoformat(e["timestamp"].replace("Z", "+00:00")) for e in ev if e.get("timestamp")]
    calls = []
    for e in ev:
        if e.get("type") == "assistant":
            for b in (e.get("message") or {}).get("content") or []:
                if isinstance(b, dict) and b.get("type") == "tool_use":
                    t = dt.datetime.fromisoformat(e["timestamp"].replace("Z", "+00:00"))
                    calls.append({"minute": round((t - ts[0]).total_seconds() / 60.0, 1), "tool": b["name"],
                                  "command": (b.get("input") or {}).get("command", "")})
    return {"first": ts[0], "last": ts[-1], "calls": calls}


def main() -> None:
    OUT.mkdir(exist_ok=True)
    keys = json.loads((SET / "drafts" / "PV" / "keys.json").read_text())[TASK]
    rec = {r["id"]: r for r in json.loads((SET / "drafts" / "PV" / "records.json").read_text())}[TASK]
    pilot = [r for r in json.loads((ROOT / "results" / "real_pilot_runs.json").read_text()) if r["task"] == TASK]
    agent, bare, haiku = RUNS / "opus_real_full" / TASK, RUNS / "opus_real_bare" / TASK, RUNS / "haiku55_real_full" / TASK

    # ------------------------------------------------------------------ monthly series
    ref = {s: WORK / "runs" / s / "output" / "output.scen1" for s in ("scenario1", "scenario5")}
    R = {
        "usgs_archive_622": {"scenario1": usgs_series("scen1"), "drought": usgs_series("scen5")},
        "reference_681": {"scenario1": run_series(ref["scenario1"]), "drought": run_series(ref["scenario5"])},
        "opus_agent_published_closure": {"scenario1": run_series(agent / "runs" / "s1" / "output" / "output.scen1"),
                                         "drought": run_series(agent / "runs" / "s5" / "output" / "output.scen5")},
        "opus_agent_reported": {"scenario1": run_series(agent / "runs" / "s1c" / "output" / "output.scen1"),
                                "drought": run_series(agent / "runs" / "s5c" / "output" / "output.scen5")},
        "opus_bare_not_delivered": {"scenario1": run_series(bare / "runs" / "s1" / "output" / "output.scen1"),
                                    "drought": run_series(bare / "runs" / "s5" / "output" / "output.scen1")},
    }
    for src in R:
        for sc in R[src]:
            assert len(R[src][sc]["time_d"]) == 511, (src, sc)
    values = {src: five(R[src]) for src in R}
    tol = {n: rec["tol"][n][1] for n, _ in KEYS}
    assert all(rec["tol"][n][0] == "rel" for n, _ in KEYS)
    truth = {n: keys["answer"][n] for n, _ in KEYS}
    for n, _ in KEYS:                                           # the archive series reproduce the key
        assert abs(values["usgs_archive_622"][n] / truth[n] - 1.0) < 1e-7, n
        assert abs(values["reference_681"][n] / keys["reference_result"][n] - 1.0) < 1e-12, (n, values["reference_681"][n])
    dev = lambda v: {n: abs(v[n] / truth[n] - 1.0) / tol[n] for n, _ in KEYS}

    # scenario 1 against the drought, 2021-2025 means
    quantities = [("flow_upstream_gage_m3_d", "m3/d"), ("river_flow_m3_d", "m3/d"), ("river_tds_mg_l", "mg/L"),
                  ("to_streams_kg_d", "kg/d"), ("to_et_kg_d", "kg/d"), ("streams_to_groundwater_tds_kg_d", "kg/d")]
    compare = {}
    for src in ("usgs_archive_622", "reference_681", "opus_agent_reported"):
        compare[src] = {}
        for q, u in quantities + ([] if src == "usgs_archive_622" else
                                  [("recharge_precipitation_m3_d", "m3/d"), ("recharge_irrigation_m3_d", "m3/d"),
                                   ("creek_loss_to_aquifer_m3_d", "m3/d"), ("et_water_m3_d", "m3/d"),
                                   ("groundwater_to_streams_water_net_m3_d", "m3/d")]):
            a, b = mean60(R[src]["scenario1"], q), mean60(R[src]["drought"], q)
            compare[src][q] = {"unit": u, "scenario1": a, "drought": b, "drought_over_scenario1": (b / a if a else None),
                               "change_pct": (100.0 * (b - a) / a if a else None)}
    U, X = compare["usgs_archive_622"], compare["reference_681"]
    us5 = R["usgs_archive_622"]["drought"]
    t = np.array(us5["time_d"])
    m60 = (t > day(2021, 1, 1) + 0.5)
    c5, c1 = np.array(us5["river_tds_mg_l"])[m60], np.array(R["usgs_archive_622"]["scenario1"]["river_tds_mg_l"])[m60]
    q5 = np.array(us5["flow_upstream_gage_m3_d"])[m60]
    month_of = lambda x: date_of(x - 1)[:7]                     # a monthly step ends at midnight after its last day
    extremes = {"river_tds_drought_max_mg_l": float(c5.max()), "river_tds_drought_max_month": month_of(t[m60][c5.argmax()]),
                "river_tds_drought_min_mg_l": float(c5.min()), "river_tds_scenario1_min_max_mg_l": [float(c1.min()), float(c1.max())],
                "flow_upstream_gage_drought_min_m3_d": float(q5.min()), "flow_upstream_gage_drought_min_month": month_of(t[m60][q5.argmin()]),
                "flow_upstream_gage_drought_max_m3_d": float(q5.max())}

    def version_shift(sc, key):
        x, y = np.array(R["reference_681"][sc][key]), np.array(R["usgs_archive_622"][sc][key])
        return {"time_steps": int(len(x)), "max_rel_diff_2021_2025": float(np.abs(x[m60] / y[m60] - 1.0).max()),
                "median_rel_diff_all_steps": float(np.median(np.abs(x / y - 1.0)))}
    shift = {sc: {k: version_shift(sc, k) for k in ("to_streams_kg_d", "river_tds_mg_l", "river_flow_m3_d")} for sc in ("scenario1", "drought")}
    same = lambda a, b: bool(all(np.array_equal(np.array(R[a][sc][k]), np.array(R[b][sc][k]))
                                 for sc in ("scenario1", "drought") for k in ("to_streams_kg_d", "to_et_kg_d", "river_tds_mg_l", "river_flow_m3_d")))
    maxrel = lambda a, b: float(max(np.abs(np.array(R[a][sc][k]) / np.array(R[b][sc][k]) - 1.0).max()
                                    for sc in ("scenario1", "drought") for k in ("to_streams_kg_d", "river_tds_mg_l", "river_flow_m3_d")))

    # ------------------------------------------------------------------ the drought input, as the reference built it
    ext = lambda s: WORK / "runs" / s / "model" / "externalfiles"
    q1, q5r = read_ts(ext("scenario1") / "Dolores_Qnewer.ts"), read_ts(ext("scenario5") / "Dolores_Qnewer.ts")
    b1, b5 = read_ts(ext("scenario1") / "Buckeye_base.ts"), read_ts(ext("scenario5") / "Buckeye_base.ts")
    dec = day(2020, 12, 1)
    assert [x for x in q1 if x[0] < dec] == [x for x in q5r if x[0] < dec]
    table = pd.read_csv(SET / "inputs" / TASK / "drought_inflow_2020_2021.csv")
    q5_new = [x for x in q5r if x[0] >= dec]
    measured = [{"from": date_of(a), "day": a, "m3_per_d": b} for a, b in q5_new[:7]]
    assert [m["m3_per_d"] for m in measured] == table["inflow_m3_per_d"].astype(float).tolist()
    drought_means = {(T0 + dt.timedelta(days=a)).strftime("%b"): round(b, 1) for a, b in q5_new[7:19]}   # from 16 July 2021
    assert len(drought_means) == 12 and all((T0 + dt.timedelta(days=a)).day == 16 for a, _ in q5_new[7:19])
    table9 = {}
    for n, _ in KEYS:
        m = re.search(r"cross-check Table 9, scenario 5(?: \([^)]*\))? = ([\d.]+)", keys["tolerance_basis"][n])
        table9[n] = float(m.group(1)) if m else None
    s1_means = {(T0 + dt.timedelta(days=a)).strftime("%b"): b for a, b in [x for x in q1 if x[0] >= dec][:12]}
    changed = sorted(str(p.relative_to(WORK / "runs" / "scenario5" / "model")) for p in (WORK / "runs" / "scenario5" / "model").rglob("*")
                     if p.is_file() and (WORK / "runs" / "scenario1" / "model" / p.relative_to(WORK / "runs" / "scenario5" / "model")).exists()
                     and p.suffix.lower() not in (".lst", ".csv")
                     and p.read_bytes() != (WORK / "runs" / "scenario1" / "model" / p.relative_to(WORK / "runs" / "scenario5" / "model")).read_bytes())
    def stepwise_mean(recs, a, b):
        """time-weighted mean of a STEPWISE series over model days [a, b]"""
        tt = np.array([x[0] for x in recs] + [1e9]); vv = np.array([x[1] for x in recs])
        lo, hi = np.clip(tt[:-1], a, b), np.clip(tt[1:], a, b)
        return float(((hi - lo) * vv).sum() / (b - a))
    spec = {"scenario1": stepwise_mean(q1, day(2021, 1, 1), day(2026, 1, 1)), "drought": stepwise_mean(q5r, day(2021, 1, 1), day(2026, 1, 1))}
    hq = [x for x in read_ts(haiku / "scenario5" / "model" / "externalfiles" / "Dolores_Qnewer.ts") if dec <= x[0] < day(2021, 8, 1)]

    # ------------------------------------------------------------------ the six runs
    runs = []
    for r in pilot:
        llm, _, arm = r["cond"].split("_")
        kd = r["key_detail"] or {}
        runs.append({"llm": llm, "llm_name": LLMS[llm], "arm": "agent" if arm == "full" else "bare", "status": r["status"],
                     "keys_ok": r["keys_ok"], "keys_n": r["keys_n"], "minutes": r["minutes"],
                     "cost_usd": None if r["timeout"] else round(r["cost"], 2), "at_time_limit": bool(r["timeout"]),
                     "turns": r["turns"], "finish_check_calls": r.get("hook_calls"), "finish_check_blocks": r.get("blocks"),
                     "answer": {n: kd[n]["got"] for n, _ in KEYS} if kd else None,
                     "ratio_to_reference": {n: kd[n]["got"] / kd[n]["ref"] for n, _ in KEYS} if kd else None,
                     "deviation_in_tolerances": {n: abs(kd[n]["got"] / kd[n]["ref"] - 1.0) / tol[n] for n, _ in KEYS} if kd else None,
                     "err_over_tol_graded": {n: kd[n]["err_over_tol"] for n, _ in KEYS} if kd else None,
                     "largest_deviation_in_tolerances": max(abs(kd[n]["got"] / kd[n]["ref"] - 1.0) / tol[n] for n, _ in KEYS) if kd else None})
    by = {(r["llm"], r["arm"]): r for r in runs}
    oa = by[("opus", "agent")]
    for n, _ in KEYS:                                           # the answer file is what the reported runs give
        assert abs(oa["answer"][n] / values["opus_agent_reported"][n] - 1.0) < 1e-12, n
    closure_shift = {n: values["opus_agent_reported"][n] / values["opus_agent_published_closure"][n] - 1.0 for n, _ in KEYS}

    # ------------------------------------------------------------------ the two Opus sessions
    ta, tb = transcript("opus_real_full"), transcript("opus_real_bare")
    gate = [json.loads((RUNS / "_meta" / "opus_real_full" / TASK / "cfg" / "gate_calls" / f"call0{i}" / "call.json").read_text()) for i in (1, 2, 3)]
    last = tb["calls"][-1]
    assert "pgrep" in last["command"] and not (bare / "answer.json").exists()
    own_end = {s: dt.datetime.fromtimestamp((bare / "runs" / s / "run.log").stat().st_mtime, dt.timezone.utc) for s in ("s1", "s5", "s1a", "s5a", "s1b", "s5b")}
    minute = lambda x: round((x - tb["first"]).total_seconds() / 60.0, 1)
    bare_vals = values["opus_bare_not_delivered"]

    facts = {
        "source": {"report": "Heywood, C.E., Paschke, S.S., Mast, M.A., and Watts, K.R., 2024, Simulation of groundwater flow and brine "
                             "discharge to the Dolores River in the Paradox Valley, Colorado: USGS Scientific Investigations Report 2024-5038, doi:10.3133/sir20245038",
                   "data_release": "Heywood, C.E., Mast, M.A., and Paschke, S.S., 2024, doi:10.5066/P9ZW0FH5",
                   "model_facts": "see paper/data/example2_paradox.json, block 'model' (grid, time, packages, solver, changes needed to run on MODFLOW 6.8.1)"},
        "task": TASK,
        "what": "the report's management scenario 5: a five-year drought from December 2020, no PVU pumping (as scenario 1)",
        "request_in_short": (
            "The folder holds the USGS model as published (scenario 1: the 1987-2020 history continued to 2025 with average conditions and "
            "no PVU pumping); make it run on the installed MODFLOW 6 and change nothing else. Build the report's scenario 5, a five-year drought: "
            "no precipitation recharge from 1 December 2020; no irrigation from 1 January 2021 (no diversion from West Paradox Creek, no "
            "return-flow recharge); West Paradox Creek receives only its base flow of 1,223 m3/d; the Dolores River inflow at the upstream gage "
            "is the seven monthly values of a small table for December 2020 to June 2021 and afterwards, month by month, the mean of the "
            "measured flows of 2002, 2018 and 2020. Run scenario 5 and scenario 1 and report five means of the 60 months of 2021-2025: TDS "
            "from groundwater to the streams, TDS removed by evapotranspiration, the percent change of the stream load against scenario 1, "
            "and the TDS concentration and the flow of the river at the downstream gage near Bedrock."),
        "request_inputs": ["paradox_valley_mf6 (the published model: model/scene1 and model/externalfiles)", "drought_inflow_2020_2021.csv (seven monthly inflows, m3/d)"],
        "prompt_frame": "both arms got the same request and the sentence 'Solve every model to convergence: the values you report must not depend on the "
                        "solver's closure settings or on the starting guess'; the agent arm was also told to read the toolkit's AGENTS.md. The session limit of 120 minutes is not stated in the prompt "
                        "(it says only that a shell command may run up to 2 hours)",
        "drought_input": {
            "in_words": "four changes in five input files of three packages; nothing else differs from scenario 1 (PVU wells off in both, same evapotranspiration "
                        "package, density coupling and transport scheme)",
            "changes": [
                {"what": "Dolores River inflow at the upstream gage (Dolores River at Bedrock, USGS 09169500)",
                 "package": "SFR (streamflow routing), reach 9: INFLOW = time series 'Q'", "file": "model/externalfiles/Dolores_Qnewer.ts (m3/d, STEPWISE)",
                 "edit": "records from 1 December 2020 replaced: the seven table values dated the 1st of each month (December 2020 to June 2021, the "
                         "June value holding to 15 July), then from 16 July 2021 the drought-year monthly means on scenario 1's change dates (the 16th of each month)",
                 "specified_inflow_time_weighted_mean_2021_2025_m3_per_d": spec,
                 "table_values": measured, "drought_year_monthly_means_m3_per_d": drought_means, "scenario1_average_year_m3_per_d": s1_means},
                {"what": "inflow to West Paradox Creek (release of Buckeye Reservoir)", "package": "SFR, reach 125: INFLOW = time series 'Buckeye'",
                 "file": "model/externalfiles/Buckeye_base.ts (m3/d, STEPWISE)",
                 "edit": "1,223 m3/d (base flow) from 1 December 2020 to the end",
                 "scenario1_records_in_effect_from_dec_2020": [{"from": date_of(a), "m3_per_d": b} for a, b in b1 if a >= 11993],
                 "drought_records_from_dec_2020": [{"from": date_of(a), "m3_per_d": b} for a, b in b5 if a >= dec]},
                {"what": "recharge from precipitation", "package": "RCH 'precip' (precipitation.rch, array input, time-array series 'RCH')",
                 "file": "model/externalfiles/paradox-prism.tas",
                 "edit": "the records from day 12,115 (1 December 2020) on: CONSTANT 0.0008 m/d -> 0 (scenario 1: 5,727 m3/d over the model, constant in 2021-2025)"},
                {"what": "irrigation: return-flow recharge", "package": "RCH 'irrig'", "file": "model/externalfiles/testy.rch",
                 "edit": "every stress-period block from 441 (January 2021) on replaced by zero recharge (scenario 1: 4,629 m3/d in April-September, "
                         "2,315 m3/d as 2021-2025 mean)"},
                {"what": "irrigation: diversion from West Paradox Creek (Galloway Ditch)", "package": "SFR, reach 151: RUNOFF (negative = diversion)",
                 "file": "model/scene1/transient.sfr",
                 "edit": "RUNOFF -4,629.229 m3/d in April-September -> 0 from stress period 441 on"},
            ],
            "files_that_differ_between_the_reference_runs": changed,
        },
        "keys": [{"name": n, "unit": u, "reference_usgs_archive": truth[n], "tolerance": rec["tol"][n],
                  "usgs_report_table9": table9[n],
                  "reference_run_681_key_file": keys["reference_result"][n], "reference_rerun_681_here": values["reference_681"][n],
                  "reference_run_shift_in_tolerances": keys["reference_shift"][n]} for n, u in KEYS],
        "keys_note": "reference = USGS's archived output of scenario 5 and scenario 1 (data release, MODFLOW 6.2.2), unrounded, means of the 60 rows of "
                     "stress periods 441-500; the report's Table 9 states 165,349 and 27,952 kg/d and +15 percent (as recorded in the key file); no report value for "
                     "the river concentration and flow. Tolerance 1 % of the value, except the percent change: 5 % of its value (owner's decision of "
                     "2026-11-16: 1 % of a percent change would allow only 0.15 percentage points)",
        "values_2021_2025": values,
        "values_note": "the five requested values recomputed here from the monthly output of each source (paper/data/example3_series.json): "
                       "usgs_archive_622 = the reference; reference_681 = the benchmark's reference solution rerun on MODFLOW 6.8.1; "
                       "opus_agent_reported = the runs the Opus agent answer was read from; opus_agent_published_closure = its runs at the published "
                       "closures; opus_bare_not_delivered = the two finished runs of the bare Opus session",
        "scenario1_against_drought_2021_2025_means": compare,
        "extremes_usgs_archive_2021_2025": extremes,
        "what_the_drought_does_in_words": (
            "USGS's archived output, means of 2021-2025, scenario 1 -> drought: river flow at the upstream gage "
            f"{U['flow_upstream_gage_m3_d']['scenario1']:,.0f} -> {U['flow_upstream_gage_m3_d']['drought']:,.0f} m3/d and at the downstream gage "
            f"{U['river_flow_m3_d']['scenario1']:,.0f} -> {U['river_flow_m3_d']['drought']:,.0f} m3/d ({U['river_flow_m3_d']['change_pct']:+.0f} %); "
            f"TDS from groundwater to the streams {U['to_streams_kg_d']['scenario1']:,.0f} -> {U['to_streams_kg_d']['drought']:,.0f} kg/d "
            f"({U['to_streams_kg_d']['change_pct']:+.1f} %); TDS removed by evapotranspiration {U['to_et_kg_d']['scenario1']:,.0f} -> "
            f"{U['to_et_kg_d']['drought']:,.0f} kg/d ({U['to_et_kg_d']['change_pct']:+.0f} %); river TDS at the downstream gage "
            f"{U['river_tds_mg_l']['scenario1']:,.0f} -> {U['river_tds_mg_l']['drought']:,.0f} mg/L ({U['river_tds_mg_l']['drought_over_scenario1']:.2f} times), "
            f"with a monthly maximum of {extremes['river_tds_drought_max_mg_l']:,.0f} mg/L in {extremes['river_tds_drought_max_month']}, the month of the "
            f"lowest flow ({extremes['flow_upstream_gage_drought_min_m3_d']:,.0f} m3/d at the upstream gage). Reference rerun on 6.8.1: recharge from "
            f"precipitation {X['recharge_precipitation_m3_d']['scenario1']:,.0f} -> 0 and from irrigation {X['recharge_irrigation_m3_d']['scenario1']:,.0f} -> 0 m3/d; "
            f"leakage of West Paradox Creek to the aquifer {X['creek_loss_to_aquifer_m3_d']['scenario1']:,.0f} -> "
            f"{X['creek_loss_to_aquifer_m3_d']['drought']:,.0f} m3/d (no outflow at its last reach in 2021-2025 in either scenario); net water exchange between aquifer and streams "
            f"{X['groundwater_to_streams_water_net_m3_d']['scenario1']:,.0f} -> {X['groundwater_to_streams_water_net_m3_d']['drought']:,.0f} m3/d "
            "(negative: the streams lose water to the aquifer); water removed by evapotranspiration "
            f"{X['et_water_m3_d']['scenario1']:,.0f} -> {X['et_water_m3_d']['drought']:,.0f} m3/d"),
        "per_time_step_shift_reference_681_vs_usgs_622": shift,
        "opus_agent_published_closure_runs_equal_reference_rerun": same("opus_agent_published_closure", "reference_681"),
        "opus_agent_published_closure_vs_reference_rerun_max_rel_diff": maxrel("opus_agent_published_closure", "reference_681"),
        "opus_bare_runs_vs_reference_rerun_max_rel_diff": maxrel("opus_bare_not_delivered", "reference_681"),
        "runs": runs,
        "runs_summary": {"correct": sum(r["status"] == "CORRECT" for r in runs), "wrong": sum(r["status"] == "WRONG" for r in runs),
                         "no_answer": sum(r["status"] == "MISSING" for r in runs)},
        "opus_agent_session": {
            "minutes": oa["minutes"], "cost_usd": oa["cost_usd"], "turns": oa["turns"], "tool_calls": len(ta["calls"]),
            "tool": "Bash only" if {c["tool"] for c in ta["calls"]} == {"Bash"} else sorted({c["tool"] for c in ta["calls"]}),
            "steps": [
                "minute 0-1: read AGENTS.md and the published input files (name files, time discretisation, SFR, the two inflow series, the two recharge packages, "
                "solver settings); called skill.py with the package list (GWF GWT SFR SFT MAW MWT BUY EVT RCH timeseries): gwf-, gwt-, sfr-, maw-, buy- and "
                "timeseries-builder loaded",
                "minute 1-2: copied the model; Windows path separators -> slashes, four file-name case mismatches fixed, output folder created; the first MODFLOW "
                "start stopped at once ('Unexpected file size for binary input array STRT'): 6.8.1 rejects the two binary starting arrays with one header per layer; "
                "read them with flopy and wrote full-precision text arrays with the same values",
                "minute 2-15: scenario 1 at the published solver closures: 12 min 47 s, normal termination, no unconverged step",
                "minute 15-16: wrote make_s5.py, which turns the running scenario-1 copy into scenario 5 (see how_it_built_the_drought), printed the twelve "
                "drought-year means and compared the two folders with diff",
                "minute 16-28: scenario 5 at the published closures (normal termination) beside two copies with much tighter closures (flow outer closure "
                "1e-4 m against the published 0.01 m, transport 1e-6 against 1e-3 kg/m3), which stopped in the first stress period (transport stalls at 2.5e-6)",
                "minute 28-33: two more settings stopped early (transport 1e-5: stress period 2; then flow outer closure 0.002 m: stress period 59); the flow "
                "solution oscillates by 1e-3 to 7e-3 m in single cells of layer 1",
                "minute 33-56: four runs side by side (22 min): flow outer closure 0.01 m (published) with tighter inner and transport closures stopped in stress "
                "period 72; flow outer closure 0.005 m, inner closures 1e-5 m and 1e-4, transport closures 1e-5 and 1e-6 with the simulation option CONTINUE ran "
                "to the end in both scenarios: flow converged in every step, transport stalled at about 1.5e-5 kg/m3 in five stress periods before 2020 "
                "(85, 108, 121, 389, 425)",
                "minute 56-57: extract.py computed the five values for both closure settings (largest difference 0.08 percent, the percent change; see "
                "reported_vs_published_closure_rel_diff) and the session printed the applied forcings from the output (zero recharge, creek inflow 1,223 m3/d, "
                "river inflow following the table)",
                "minute 57-59: wrote answer.json through the toolkit (answer.py: provenance of each key from 60 to 240 monthly readings), filled placement.json and "
                "the issues list, ran finish_gate.py itself three times and settled what it raised (see finish_check.agent_own_runs)",
                "minute 60-62: final reply; the Stop hook blocked twice on nine FAIL lines of one rule and released the session at the third call",
            ],
            "how_it_built_the_drought": {
                "script": "make_s5.py (94 lines), applied to a copy of its scenario-1 folder that already ran on 6.8.1",
                "edits": [
                    "paradox-prism.tas: CONSTANT value of every time-array record from day 12,115 (1 December 2020) set to 0.0",
                    "testy.rch: every PERIOD block from 441 on replaced by 'RECHARGE CONSTANT 0.0'",
                    "transient.sfr: '151 RUNOFF <value>' set to 0 in every PERIOD block from 441 on",
                    "Buckeye_base.ts: every record from day 12,115 on set to 1223",
                    "Dolores_Qnewer.ts: records before day 12,115 kept; the seven table values on the 1st of December 2020 to June 2021; from 16 July 2021 the "
                    "mean of the 2002, 2018 and 2020 values of the calendar month (December 2020 from the table) on scenario 1's dates (the 16th)",
                    "output folder renamed to output.scen5 in eight name, output-control and observation files",
                ],
                "check": "diff of the two model folders; later the forcings read back from the model output",
                "left_as_in_scenario1_and_said_so": "the regional inflow beneath the breccia (brine-time.wel, driven by a precipitation series delayed by 8 months): "
                                                    "the request names precipitation recharge only",
            },
            "mf6_starts": 13, "mf6_complete_simulations": 4,
            "mf6_runs_detail": "1 failed start (binary header); scenario 1 and scenario 5 at the published closures (complete, normal termination); 8 starts at "
                               "tighter closures that stopped on non-convergence (stress period 1, 2, 59, 72); 2 complete runs at the final tighter closures with "
                               "the option CONTINUE (five transport steps before 2020 not at the tighter closure)",
            "how_it_read_the_answer": "extract.py: rows with time > 12,146.5 d (60 rows, checked by an assertion; the first try with >= 12,146 gave 61 rows and "
                                      "stopped) of the transport budget CSV (SFT(STREAMS)_OUT - SFT(STREAMS)_IN; EVTA(SSM_EVT-1)_OUT), of the concentration observation "
                                      "of stream reach 124 (x 1000: kg/m3 -> mg/L) and of the flow observation DOWN_Q (inflow to reach 124); percent change from "
                                      "the two scenario means",
            "reported_values_from": "the tighter-closure runs (s1c, s5c)",
            "reported_vs_published_closure_rel_diff": closure_shift,
            "skills_loaded": json.loads((agent / ".skills_loaded.json").read_text())["skills"],
            "toolkit_tools_used": ["skill.py", "answer.py (note_provenance, write_answer)", "placement.json statement", "trace.json (answers to the checks)",
                                   "finish_gate.py (three times by the agent, then three times by the Stop hook)"],
            "finish_check": {
                "agent_own_runs": [
                    "first run: no simulation found (the runs lay four folders deep) and two keys outside the band of the independent estimate "
                    "(Sonnet 5.5, 11 s, 0.018 USD): percent change 15.06 against an estimate of 1, river flow 81,674 against 400,000 m3/d",
                    "the agent linked the two answer runs into the work folder and answered both flags in trace.json with a reason instead of moving the answer "
                    "(the estimate ignored the given drought inflows; the lower river stage raises the gradient towards the river)",
                    "second run: request trace, physics, placement and provenance passed; left: nine FAIL lines of the time-series rule and five request "
                    "numbers 'not found' (report year and number, DOI, the two gage numbers), which it explained in trace.json",
                    "it then checked the rule against the input (the nine PVU wells first use the series in stress period 96, which starts at day 3,196, "
                    "the first time of the series) and recorded it as a false alarm; the published file stayed unchanged",
                ],
                "hook_calls": len(gate), "blocks": sum(g["rc"] == 2 for g in gate), "released": gate[-1]["rc"] == 0,
                "seconds_per_call": round(float(np.mean([g["gate_s"] for g in gate])), 1),
                "final_report": "request trace: 11 quantities traced, 0 open, 5 answered in trace.json; physics and placement ok; independent estimate: 5 keys "
                                "compared, 3 within the band, 2 outside and answered; provenance: 5 keys, 3 re-read equal, 0 failed; convergence not tested "
                                "(one run took 1,339 s, budget 300 s); remaining: 9 FAIL lines of the time-series rule (the PVU rate series starts at day 3,196; "
                                "false alarm) and 17 warnings",
                "changed_the_answer": False,
            },
            "issues_reported": len(next(r for r in pilot if r["cond"] == "opus_real_full")["issues"]),
        },
        "opus_bare_session": {
            "status": "no answer.json at the 120-minute limit (session killed, return code -9)",
            "tool_calls": len(tb["calls"]), "last_transcript_entry_minute": minute(tb["last"]),
            "mf6_starts": 15, "mf6_complete_simulations": 2,
            "mf6_runs_detail": "3 starts while porting (2 input errors, 1 two-minute test); scenario 1 and scenario 5 at the published closures (complete); "
                               "10 starts at tighter closures, all stopped on non-convergence (stress period 1, 2, 59, 72)",
            "timeline": [
                "minute 0-1: read the published input files",
                "minute 2-4: three MODFLOW starts while porting: Windows paths (time-discretisation file not found), then the binary starting arrays "
                "('Unexpected file size for binary input array STRT'), then a 2-minute test that ran; port.sh: slashes, file-name case, starting arrays "
                "rewritten as full-precision text",
                "minute 5-6: build_s5.py (the same four changes as the reference; inflow dates as the reference), diff of the two folders; two commands "
                "were refused by the shell's safety check on 'rm'",
                f"minute 6-19: four runs side by side: scenario 1 and scenario 5 at the published closures ended normally (output written at minute "
                f"{minute(own_end['s5'])} and {minute(own_end['s1'])}); the two copies with much tighter closures (flow 1e-4 m, transport 1e-6) stopped in the first stress period",
                "minute 19-28: two more tighter settings stopped (stress period 2, step 12; stress period 59)",
                "minute 28.4: started four more closure tests in the background (published flow closure with transport closure 1e-5; flow outer closure 0.003 m)",
                "minute 28.7: analyze.py printed the 2021-2025 means of the two finished runs (see values_in_hand)",
                "minute 28.9: compared the two outputs (identical to day 12,115; river inflow following the table)",
                f"minute {last['minute']}: last command: a shell loop that sleeps while any MODFLOW process of the user account exists "
                "('while pgrep -u $USER -f envs/flopy/bin/mf6; do sleep 30; done'), then the tails of the four logs; Bash time limit set to 2 hours. "
                "It never returned; the transcript ends here",
            ],
            "at_the_limit": "inside that one waiting command (91 minutes); no answer file had been written",
            "its_four_test_runs_ended_at_minute": {s: minute(own_end[s]) for s in ("s1a", "s5a", "s1b", "s5b")},
            "its_four_test_runs_result": "all four stopped on non-convergence (s1a, s5a: transport in stress period 72; s1b, s5b: flow in stress period 59), by their "
                                         "logs and file times, about 3 minutes after the waiting command began",
            "had_results_before_the_limit": True,
            "values_in_hand": {"printed_at_minute": 28.7,
                               "printed": {"scenario5": {"tds_to_streams_kg_per_d": 165327.9592, "tds_to_et_kg_per_d": 27946.6785,
                                                         "river_tds_near_bedrock_mg_per_l": 2770.9645, "river_flow_near_bedrock_m3_per_d": 81673.8567},
                                           "scenario1": {"tds_to_streams_kg_per_d": 143699.2364}},
                               "note": "four of the five values and both terms of the fifth were on the screen; the percent change itself was not printed",
                               "recomputed_from_its_output_files": bare_vals, "deviation_in_tolerances": dev(bare_vals)},
            "not_shown_by_the_transcript": "why the loop did not end after its own four runs had stopped. Two possible causes, neither recorded in the "
                                           "transcript: (1) 'pgrep -f' matches full command lines, and the shell that runs the loop carries the pattern text in "
                                           "its own command line, so the loop can keep itself alive (seen in a check while preparing this file: the same kind of "
                                           "pgrep call listed its own wrapper shell when no MODFLOW was running; newer version of the same command-line tool); "
                                           "(2) the pattern also matches MODFLOW processes of other sessions of the account (the Opus agent session on this task "
                                           "ran MODFLOW from 00:26 to 01:21, by its transcript; whether on the same machine is not recorded)",
        },
        "haiku_agent_error": (
            "Haiku 5.5 with the agent dated the seven table inflows from the 16th of each month (16 December 2020 to 16 June 2021), as the model's "
            "average-year series is dated, although the request says each value applies to its calendar month; the river TDS near Bedrock came out at "
            f"{by[('haiku55', 'agent')]['answer']['river_tds_near_bedrock_mg_per_l']:,.0f} against {truth['river_tds_near_bedrock_mg_per_l']:,.0f} mg/L "
            f"({100 * (1 - by[('haiku55', 'agent')]['ratio_to_reference']['river_tds_near_bedrock_mg_per_l']):.1f} % low, "
            f"{by[('haiku55', 'agent')]['deviation_in_tolerances']['river_tds_near_bedrock_mg_per_l']:.1f} tolerances); its other four values are within tolerance."),
        "haiku_agent_inflow_records_dec2020_jul2021": [{"from": date_of(a), "m3_per_d": b} for a, b in hq],
        "haiku_bare_session": "no answer.json at the 120-minute limit. By its transcript it had both runs finished at the published closures at "
                              "minute 33 (river TDS 1,171 and 2,771 mg/L on the screen) and spent the rest on closure tests; its last command "
                              "(minute 104) was one more full run with a tighter transport closure",
        "figure": {
            "file": "paper/figures/fig_case_drought.png (and .pdf)", "size": "190 mm wide, about 108 mm tall",
            "panels": {
                "a": "monthly flow of the Dolores River at the upstream gage (outflow of stream reach 9; the inflow the scenario sets), 2017-2025, log scale: "
                     "scenario 1 (grey) and the drought (blue) in the Opus agent run, USGS's archived output as dots (2021-2025)",
                "b": "monthly net TDS flux from groundwater to the streams (t/d), the same four series",
                "c": "monthly TDS concentration of the river at the downstream gage near Bedrock (mg/L, log scale), the same four series",
                "d": "the five requested values: deviation of each of the six runs from the USGS value in tolerances (log scale), with the tolerance line, the "
                     "benchmark's reference run on MODFLOW 6.8.1 as a tick, and a band for the two runs without an answer"},
            "notes": "lines = the runs the Opus agent answer was read from (s1c, s5c); each monthly value is drawn at the middle of its time step; the shaded "
                     "window is 2021-2025, whose 60-month means are graded; the means printed in panels a-c are those of the agent run"},
        "files": {"series": "paper/data/example3_series.json", "figure": "paper/figures/fig_case_drought.png", "scripts": ["paper/scripts/example3_rerun.py", "paper/scripts/example3_extract.py",
                                                                             "paper/scripts/fig_example3.py"]},
    }
    (OUT / "example3_drought.json").write_text(json.dumps(facts, indent=1))
    series = {"note": "Paradox Valley model (USGS SIR 2024-5038), task PPV03: monthly model output, 511 time steps; time_d = days since "
                      "1 October 1987 (end of the step). usgs_archive_622: USGS's archived output (MODFLOW 6.2.2); reference_681: the benchmark's "
                      "reference solution rerun on MODFLOW 6.8.1 (paper/scripts/example3_rerun.py); opus_agent_reported: the runs the Opus agent "
                      "answer was read from; opus_agent_published_closure: its runs at the published closures; opus_bare_not_delivered: the two "
                      "finished runs of the bare Opus session. inflow_upstream_gage = outflow of stream reach 9; river_flow = inflow to reach 124; "
                      "river_tds = concentration observation of reach 124 x 1000",
              "series": {src: {sc: {k: [round(x, 4) for x in v] for k, v in d.items()} for sc, d in pair.items()} for src, pair in R.items()}}
    (OUT / "example3_series.json").write_text(json.dumps(series))
    print("wrote", OUT / "example3_drought.json", OUT / "example3_series.json")
    for n, u in KEYS:
        print(f"{n:36s} USGS {truth[n]:14.4f}  rerun {values['reference_681'][n]:14.4f}  Opus agent {oa['answer'][n]:14.4f}  "
              f"dev/tol {oa['deviation_in_tolerances'][n]:.4f}  bare (not delivered) {bare_vals[n]:14.4f}")
    for q, v in compare["usgs_archive_622"].items():
        print(f"{q:28s} scenario 1 {v['scenario1']:14.2f}  drought {v['drought']:14.2f}  ratio {v['drought_over_scenario1']:.4f}")
    print("files that differ between the reference runs:", changed)
    print("agent published-closure runs equal the rerun:", facts["opus_agent_published_closure_runs_equal_reference_rerun"],
          facts["opus_agent_published_closure_vs_reference_rerun_max_rel_diff"])
    print("6.8.1 against 6.2.2:", json.dumps(shift["drought"]))


if __name__ == "__main__":
    main()
