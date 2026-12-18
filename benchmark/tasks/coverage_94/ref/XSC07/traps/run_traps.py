"""XSC07 trap runs: each variant changes one thing; shifts are given in units of the tolerance of each key.
Traps 4 and 5 are extraction errors and are evaluated on the output of the reference runs."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model

TOL = {"lake_temp_present_C": ("abs", 0.5), "lake_temp_rise_C": ("abs", 0.1), "lake_stage_rise_m": ("abs", 0.0015),
       "outlet_flow_change_Ls": ("rel", 0.05), "well_temp_rise_C": ("abs", 0.05), "lake_heat_to_aquifer_change_GJ": ("rel", 0.05)}
ref, ex = model.run()


def record(name, what, ans, note=None):
    out = {"what": what, "keys": {}}
    for k, (kind, tol) in TOL.items():
        if k not in ans:
            continue
        shift = (ans[k] - ref[k]) / (abs(ref[k]) * tol if kind == "rel" else tol)
        out["keys"][k] = {"reference": round(float(ref[k]), 4), "trap": round(float(ans[k]), 4), "shift_in_tol": round(float(shift), 2)}
    out["max_abs_shift_in_tol"] = max(abs(v["shift_in_tol"]) for v in out["keys"].values())
    if note:
        out["note"] = note
    (HERE / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: v["shift_in_tol"] for k, v in out["keys"].items()})


TRAPS = {
    "trap1_existing_model_lake_temperature_constant": (dict(lake_active=False), "LKE left as provided: the lake is held at its observed temperature (STATUS CONSTANT)"),
    "trap2_data_issue_flow_as_m3_per_s": (dict(flow_unit=86400.0, check_present=False), "flow columns of plant_operation.csv used with their header unit (m3/s): planned flow 75 to 95 m3/s"),
    "trap3_second_outfall_enters_at_0C": (dict(outfall2_temp=False), "second outfall added to the lake (LAK INFLOW) without its temperature in LKE (EXT-INFLOW): the water enters at 0 C"),
    "trap6_unit_Ls_as_m3_per_h": (dict(flow_unit=3.6, check_present=False), "planned plant flow converted from L/s to m3/h (x 3.6) and used as m3/d"),
    "trap7_lake_withdrawal_not_updated": (dict(update_withdrawal=False), "planned plant flow entered at the outfall (SFR) but the lake withdrawal (LAK) left at the present flow"),
}
for name, (kw, what) in TRAPS.items():
    try:
        if name.startswith(("trap2", "trap6")):          # the present run is the provided one; only the planned table is misread
            a = ex["present"]
            b = model.run_case(True, **{k: v for k, v in kw.items() if k != "check_present"})
            ans = {"lake_temp_present_C": a["tlake_aug"], "lake_temp_rise_C": b["tlake_aug"] - a["tlake_aug"],
                   "lake_stage_rise_m": b["stage_aug"] - a["stage_aug"], "outlet_flow_change_Ls": b["outflow_aug_Ls"] - a["outflow_aug_Ls"],
                   "well_temp_rise_C": b["twell_end"] - a["twell_end"],
                   "lake_heat_to_aquifer_change_GJ": (b["e_adv"] + b["e_cond"]) - (a["e_adv"] + a["e_cond"])}
        else:
            ans, _ = model.run(**kw)
        record(name, what, ans)
    except Exception as exn:
        (HERE / f"{name}.json").write_text(json.dumps({"what": what, "failed": str(exn)[:400],
                                                       "note": "MF6 does not terminate normally: the uncorrected data cannot be used"}, indent=1))
        print(name, "FAILED", str(exn)[:160])
a, b = ex["present"], ex["planned"]
record("trap4_lake_heat_without_lakebed_conduction",
       "heat passing from the lake to the aquifer taken from the LKE budget term GWF alone (the conduction through the lake bed is a separate term, LAKEBED-COND)",
       {"lake_heat_to_aquifer_change_GJ": b["e_adv"] - a["e_adv"]})
record("trap5_lake_values_from_the_cell_under_the_lake",
       "lake temperature and stage read from the GWE temperature and GWF head of the layer-1 cell under the middle of the lake instead of the LKE and LAK output",
       {"lake_temp_present_C": a["tcell_under_lake_aug"], "lake_temp_rise_C": b["tcell_under_lake_aug"] - a["tcell_under_lake_aug"],
        "lake_stage_rise_m": b["head_under_lake_aug"] - a["head_under_lake_aug"]})
