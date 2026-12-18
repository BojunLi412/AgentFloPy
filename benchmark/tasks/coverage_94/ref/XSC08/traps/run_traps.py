"""XSC08 trap runs: each variant changes one thing; shifts in units of the tolerance of each key.
Traps 2, 5, 6 and 7 are extraction errors and are evaluated on the output of the reference runs."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model

TOL = {"temp_mw1_permit_C": ("abs", 0.2), "temp_change_mw1_C": ("abs", 0.1), "infiltrated_winter_1000m3": ("rel", 0.03),
       "heat_delivered_change_MWh": ("rel", 0.03), "head_change_basin_march_m": ("abs", 0.06), "river_volume_change_1000m3": ("rel", 0.06),
       "heat_stored_site_change_MWh": ("rel", 0.05)}
ref, ex = model.run()


def record(name, what, ans):
    out = {"what": what, "keys": {}}
    for k, (kind, tol) in TOL.items():
        if k not in ans:
            continue
        shift = (ans[k] - ref[k]) / (abs(ref[k]) * tol if kind == "rel" else tol)
        out["keys"][k] = {"reference": round(float(ref[k]), 4), "trap": round(float(ans[k]), 4), "shift_in_tol": round(float(shift), 2)}
    out["max_abs_shift_in_tol"] = max(abs(v["shift_in_tol"]) for v in out["keys"].values())
    (HERE / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: v["shift_in_tol"] for k, v in out["keys"].items()})


for name, kw, what in [
    ("trap1_existing_model_linear_time_series", dict(stepwise=False), "time series of the basin rate left with METHODS linear as provided"),
    ("trap3_uzf_period_block_lists_only_the_northern_cells", dict(retire="north_only"),
     "PERIOD 3 block of UZF gives the northern cells the new rate but does not list the southern cells: their old setting persists and they go on infiltrating"),
    ("trap4_unit_Ls_as_m3_per_d", dict(ls=1.0), "winter-only flow of the table in L/s divided by the area without the factor 86.4 (L/s taken as m3/d)"),
    ("trap4b_flux_not_referred_to_the_area_in_use", dict(north_area=model.BASIN_AREA),
     "after 2028 the flow is still divided by the whole basin area (6000 m2) although it is applied to the northern 3000 m2 only")]:
    try:
        ans, _ = model.run(**kw)
        record(name, what, ans)
    except Exception as e:
        (HERE / f"{name}.json").write_text(json.dumps({"what": what, "failed": str(e)[:300]}, indent=1))
        print(name, "FAILED", str(e)[:200])
a, b = ex["permit"], ex["winter"]
record("trap2_applied_instead_of_accepted_infiltration",
       "infiltrated volume and delivered heat taken from the applied rate (schedule, or the UZF / UZE budget term INFILTRATION) without the rejected part (REJ-INF)",
       {"infiltrated_winter_1000m3": b["vol_applied"] / 1000.0, "heat_delivered_change_MWh": b["heat_applied"] - a["heat_applied"]})
record("trap5_stored_heat_saturated_zone_only",
       "stored heat computed with the bulk heat capacity times the saturated volume: the grains above the water table are left out",
       {"heat_stored_site_change_MWh": b["stored_site_satonly_MWh"] - a["stored_site_satonly_MWh"]})
record("trap6_heat_counted_from_0C",
       "delivered heat taken as the MF6 energy terms (counted from 0 C) instead of above 11 C",
       {"heat_delivered_change_MWh": (b["heat_in"] + model.RHOW * model.CPW * 11.0 * b["vol_in"] / 3.6e9) - (a["heat_in"] + model.RHOW * model.CPW * 11.0 * a["vol_in"] / 3.6e9)})
record("trap7_mw1_read_from_the_site_model",
       "temperature read at layer 1, row 15, column 22 of the site model instead of the regional model",
       {"temp_mw1_permit_C": a["t_inset_cell_with_mw1_indices"], "temp_change_mw1_C": b["t_inset_cell_with_mw1_indices"] - a["t_inset_cell_with_mw1_indices"]})
