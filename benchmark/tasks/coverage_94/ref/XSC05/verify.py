"""XSC05 verification. Writes verify.json.
 1. time step: 6 and 12 steps per quarter instead of 3
 2. infeasibility of min_cut_pct: lowest lake stage of the drought for a cut of 0, 50 and 100 % (monotone) against the limit
 3. lake water balance by hand: change of lake volume from the two stages and the bed elevations of the 51 lake cells
    against the sum of the LAK budget terms; lake volume change against creek + rain - evaporation + seepage - spill
 4. choices left open: recharge arrays not set to zero on the lake bed (MF6 does not apply recharge under a wet lake);
    baseline with the diversion as provided (FRACTION) - same average-year result
"""
import json, sys, time
from pathlib import Path
import numpy as np
import flopy
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model

TOL = {"stage_base_end_ft": ("abs", 0.1), "stage_drop_drought_ft": ("abs", 0.1), "stage_gain_cut_ft": ("abs", 0.1),
       "lake_tds_rise_mgL": ("rel", 0.03), "creek_to_lake_change_acft": ("rel", 0.03), "diverted_change_acft": ("rel", 0.03)}


def shifts(a, ref):
    return {k: {"value": round(float(a[k]), 4),
                "change_in_tol": round(float((a[k] - ref[k]) / (abs(ref[k]) * t if kind == "rel" else t)), 3)}
            for k, (kind, t) in TOL.items()}


t0 = time.time()
ref, ex = model.run(search=True)
out = {"reference": ref, "runtime_reference_s": round(time.time() - t0, 1), "variants": {}}
for name, kw in {"6_steps_per_quarter": dict(steps=6), "12_steps_per_quarter": dict(steps=12),
                 "recharge_not_zeroed_on_lake_bed": dict(mask_lake=False)}.items():
    a, _ = model.run(search=False, **kw)
    out["variants"][name] = shifts(a, ref)
    print(name, {k: v["change_in_tol"] for k, v in out["variants"][name].items()}, flush=True)
bfrac = model.run_case("basefrac", drought=False, diversion="fraction")
out["baseline_with_provided_fraction_diversion"] = {"stage_end_ft": bfrac["stage_end"], "reference_stage_end_ft": ex["base"]["stage_end"],
                                                     "creek_to_lake_acft": bfrac["creek_to_lake_acft"], "reference_creek_to_lake_acft": ex["base"]["creek_to_lake_acft"]}
mins = ex["min_stage_by_cut"]
out["infeasibility"] = {"limit_ft": model.STAGE_LIMIT, "lowest_drought_stage_by_cut_ft": {str(k): v for k, v in mins.items()},
                        "shortfall_at_full_cut_ft": model.STAGE_LIMIT - mins[1.0], "shortfall_in_stage_tolerances": (model.STAGE_LIMIT - mins[1.0]) / 0.1,
                        "lowest_stage_average_climate_ft": ex["base"]["stage_min"]}
# lake volume by hand from the bed elevations
sim = flopy.mf6.MFSimulation.load(sim_ws=str(model.INP / "model"), verbosity_level=0)
gwf = sim.get_model("gwf")
top = gwf.dis.top.get_data()
cells = [tuple(r["cellid"])[1:] for r in gwf.get_package("lak").connectiondata.get_data()]
bed = np.array([top[c] for c in cells])
vol = lambda st: float((np.clip(st - bed, 0.0, None) * 600.0 * 600.0).sum() / model.ACFT)
wb = {}
for k in ("base", "drought", "cut50"):
    r = ex[k]
    wb[k] = {"volume_change_by_hand_acft": vol(r["stage_end"]) - vol(4196.223),
             "lak_budget_storage_acft": r["dstor_acft"],
             "creek+rain-evap+seepage-spill_acft": r["creek_to_lake_acft"] + r["rain_acft"] - r["evap_acft"] + r["seep_acft"] - r["lake_out_acft"]}
out["lake_water_balance"] = wb
out["highest_lake_bed_cell_ft"] = float(bed.max())
out["states"] = {k: {"stage_min_ft": ex[k]["stage_min"], "stage_end_ft": ex[k]["stage_end"], "lake_tds_end_mgL": ex[k]["tds_end"],
                     "lowest_head_ft": ex[k]["hmin"], "flow_budget_discrepancy_pct": ex[k]["disc_flow"],
                     "mass_budget_discrepancy_pct": ex[k]["disc_mass"]} for k in ("base", "drought", "cut50")}
(HERE / "verify.json").write_text(json.dumps(out, indent=1, default=float))
print(json.dumps({k: out[k] for k in ("infeasibility", "lake_water_balance", "baseline_with_provided_fraction_diversion", "highest_lake_bed_cell_ft")}, indent=1, default=float))
