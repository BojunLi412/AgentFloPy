"""XSC05 trap runs: each variant changes one thing; shifts are given in units of the tolerance of each key.
Traps 3 and 6 are extraction errors and are evaluated on the output of the reference runs.
For the infeasible key min_cut_pct (reference: null) every trap file also records what a solver in that trap would
report after the same search (a number or null) - added after the second review."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model

TOL = {"stage_base_end_ft": ("abs", 0.1), "stage_drop_drought_ft": ("abs", 0.1), "stage_gain_cut_ft": ("abs", 0.1),
       "lake_tds_rise_mgL": ("rel", 0.03), "creek_to_lake_change_acft": ("rel", 0.03), "diverted_change_acft": ("rel", 0.03)}
ref, ex = model.run(search=False)


def record(name, what, ans, note=None, min_cut="same runs as the reference: null"):
    out = {"what": what, "keys": {}}
    for k, (kind, tol) in TOL.items():
        if k not in ans:
            continue
        shift = (ans[k] - ref[k]) / (abs(ref[k]) * tol if kind == "rel" else tol)
        out["keys"][k] = {"reference": round(float(ref[k]), 4), "trap": round(float(ans[k]), 4), "shift_in_tol": round(float(shift), 2)}
    out["max_abs_shift_in_tol"] = max(abs(v["shift_in_tol"]) for v in out["keys"].values())
    out["min_cut_pct"] = {"reference": None, "trap": min_cut,
                          "changes": isinstance(min_cut, (int, float))}
    if note:
        out["note"] = note
    (HERE / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: v["shift_in_tol"] for k, v in out["keys"].items()}, "min_cut_pct:", min_cut)


TRAPS = {
    "trap1_existing_model_diversion_fraction": (dict(diversion="fraction"), "diversion left as in the provided file (priority FRACTION; the cut applied to the fraction)"),
    "trap2_lak_weir_without_unit_conversion": (dict(lak_conv=False), "weir outlet added without LENGTH_CONVERSION / TIME_CONVERSION in the LAK options (model in feet and days)"),
    "trap4_unit_recharge_inches_as_feet": (dict(rch_factor=1.0 / model.QTR), "drought recharge arrays (inches per quarter) divided by 91.25 d but not by 12"),
    "trap5_creek_tds_not_changed": (dict(creek_tds=False), "drought creek inflow changed in SFR but the inflow concentration of the SFT package left at 180 mg/L"),
}
for name, (kw, what) in TRAPS.items():
    try:
        ans, e = model.run(search=True, **kw)
        record(name, what, ans, min_cut=ans["min_cut_pct"],
               note={"lowest_drought_stage_ft": round(e["drought"]["stage_min"], 3), "base_end_stage_ft": round(e["base"]["stage_end"], 3),
                     "lowest_drought_stage_by_cut_ft": {str(k): round(v, 3) for k, v in e["min_stage_by_cut"].items()}})
    except Exception as exn:
        (HERE / f"{name}.json").write_text(json.dumps({"what": what, "failed": str(exn)[:300]}, indent=1))
        print(name, "FAILED", str(exn)[:200])
b, d = ex["base"], ex["drought"]
record("trap3_lake_values_from_the_cell_under_the_lake",
       "lake stage and lake TDS read from the head and concentration of the layer-1 cell under the middle of the lake instead of the LAK stage and LKT concentration output",
       {"stage_base_end_ft": b["head_under_lake"], "stage_drop_drought_ft": b["head_under_lake"] - d["head_under_lake"],
        "lake_tds_rise_mgL": d["conc_under_lake"] - b["conc_under_lake"]})
record("trap6_creek_delivery_from_ext_outflow",
       "creek water reaching the lake taken from the EXT-OUTFLOW term of the last creek reach (zero, the water leaves through the mover: TO-MVR)",
       {"creek_to_lake_change_acft": d["creek_ext_outflow_acft"] - b["creek_ext_outflow_acft"]})
