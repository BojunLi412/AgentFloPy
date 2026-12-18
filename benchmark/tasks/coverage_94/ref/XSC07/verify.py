"""XSC07 verification. Writes verify.json.
 1. time step: 24 and 48 steps per year instead of 12 (the monthly series stay monthly)
 2. alternative formulation: the second outfall is put into the last brook reach (SFR inflow + SFE temperature) and
    reaches the lake through the mover, instead of LAK inflow + LKE EXT-INFLOW temperature
 3. lake water balance by hand, end of August 2029: change of the outlet flow against the second outfall
 4. lake heat balance by hand, year 2029: sum of the LKE budget terms against the change of the heat stored in the
    lake computed from stage, bed elevations and lake temperature at the start and end of 2029
"""
import json, sys, time
from pathlib import Path
import numpy as np
import flopy
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model

TOL = {"lake_temp_present_C": ("abs", 0.5), "lake_temp_rise_C": ("abs", 0.1), "lake_stage_rise_m": ("abs", 0.0015),
       "outlet_flow_change_Ls": ("rel", 0.05), "well_temp_rise_C": ("abs", 0.05), "lake_heat_to_aquifer_change_GJ": ("rel", 0.05)}


def shifts(a, ref):
    return {k: {"value": round(float(a[k]), 4),
                "change_in_tol": round(float((a[k] - ref[k]) / (abs(ref[k]) * t if kind == "rel" else t)), 3)}
            for k, (kind, t) in TOL.items()}


t0 = time.time()
ref, ex = model.run()
out = {"reference": ref, "runtime_reference_s": round(time.time() - t0, 1), "variants": {}}
for name, kw in {"24_steps_per_year": dict(steps=24), "48_steps_per_year": dict(steps=48),
                 "second_outfall_through_the_last_brook_reach": dict(outfall2_via_brook=True)}.items():
    a, _ = model.run(**kw)
    out["variants"][name] = shifts(a, ref)
    print(name, {k: v["change_in_tol"] for k, v in out["variants"][name].items()}, flush=True)
# lake volume from the bed elevations of the provided DIS file
sim = flopy.mf6.MFSimulation.load(sim_ws=str(model.INP / "model"), verbosity_level=0)
gwf = sim.get_model("gwf")
top = gwf.dis.top.get_data()
cells = [tuple(r["cellid"])[1:] for r in gwf.get_package("lak").connectiondata.get_data()]
bed = np.array([top[c] for c in cells])
vol = lambda st: float((np.clip(st - bed, 0.0, None) * 2500.0).sum())
hb = {}
for k in ("present", "planned"):
    r = ex[k]
    b = r["lke_budget_2029_GJ"]
    stor_hand = 1000.0 * 4184.0 * (vol(r["stage_end"]) * r["tlake_end"] - vol(r["stage_start_2029"]) * r["tlake_start_2029"]) / 1e9
    hb[k] = {"lke_budget_terms_2029_GJ": b, "sum_of_all_terms_except_storage_GJ": sum(v for n, v in b.items() if n != "STORAGE"),
             "storage_change_by_hand_GJ": stor_hand, "lake_volume_end_m3": vol(r["stage_end"])}
out["lake_heat_balance_2029"] = hb
a, b = ex["present"], ex["planned"]
out["water_balance_august_2029_Ls"] = {"second_outfall": 20.0, "change_of_outlet_flow": b["outflow_aug_Ls"] - a["outflow_aug_Ls"],
                                        "note": "the plant loop adds and removes the same flow; the rest of the 20 L/s leaves as extra lake seepage"}
out["states"] = {k: {"lake_T_min_C": ex[k]["tlake_min"], "lake_T_max_C": ex[k]["tlake_max"], "aquifer_T_min_C": ex[k]["tmin"],
                     "aquifer_T_max_C": ex[k]["tmax"], "flow_budget_discrepancy_pct": ex[k]["disc_gwf"],
                     "energy_budget_discrepancy_pct": ex[k]["disc_gwe"]} for k in ex}
out["highest_lake_bed_cell_m"] = float(bed.max())
(HERE / "verify.json").write_text(json.dumps(out, indent=1, default=float))
print(json.dumps({k: out[k] for k in ("lake_heat_balance_2029", "water_balance_august_2029_Ls", "states", "highest_lake_bed_cell_m")}, indent=1, default=float))
