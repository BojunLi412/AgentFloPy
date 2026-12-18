"""XRD05 trap runs: one wrong setup per listed trap; shift of every key relative to its tolerance.
Writes traps/trap<N>_<name>.json and traps/summary.json."""
import json
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model  # noqa: E402

TOL = {"mass_removed_lb": ("rel", 0.10), "c_ew1_10yr_ug_L": ("rel", 0.08), "c_mw5_10yr_ug_L": ("rel", 0.10),
       "capture_fraction_ew1": ("abs", 0.05)}
TRAPS = {
    "trap1_mf6_behavior_tvk_changes_K_but_not_K33": (dict(tvk_k33=False), None,
        "TVK lists only K for the grout cells: the vertical conductivity of the window keeps its old value and the "
        "window still leaks (identical to no grouting at all, see trap1b)."),
    "trap1b_no_grouting_for_comparison": (dict(grout=False), None, "No TVK at all (window never sealed)."),
    "trap2_mf6_behavior_no_mwt_for_the_open_borehole": (dict(mwt=False), None,
        "GWT without an MWT package: the water that the open borehole OW-3 takes from the upper sand leaves at "
        "the cell concentration, the water it puts into the gravel enters with concentration zero."),
    "trap3_mf6_behavior_ath2_defaults_to_ath1": (dict(dsp=dict(ath2=None, atv=0.1)), None,
        "DSP with ALH = 10, ATH1 = 1 and ATV = 0.1 only: ATH2 (transverse vertical dispersivity for horizontal flow) "
        "silently takes the value of ATH1 = 1 ft."),
    "trap4_weak_sink_particles_pass_the_ew1_cells": (dict(stop_rule="none"), None,
        "PRT default: EW-1 takes only part of the water passing its two cells (weak sinks), so no particle stops "
        "there."),
    "trap5_cell_vs_wellbore_concentration_of_the_layer3_cell": ({}, "_c_ew1_cells_by_layer_10yr",
        "Correct model, but the pumped-water concentration is read from the upper screened cell instead of the "
        "well (MWT) concentration, which is the flow-weighted mix of both screened layers."),
    "trap6_missing_ssm_boundary_inflow_without_concentration": (dict(ghb_conc=False), None,
        "No auxiliary concentration / SSM entry for the GHB inflow: the gravel inflow is clean."),
    "trap7_package_geometry_ew1_connected_to_layer_3_only": (dict(ew_layers=(3,)), None,
        "EW-1 connected to layer 3 only although its screen (-12 to -34 ft) spans layers 3 and 4."),
    "trap8_unit_conversion_mass_without_litres_per_cubic_foot": (dict(lb=1.0e-9 * 2.20462262), None,
        "Model mass (ug/L x ft3) converted to pounds as if it were micrograms (factor 28.3 L/ft3 forgotten)."),
}

if __name__ == "__main__":
    ref = json.loads((HERE.parent / "answer.json").read_text())
    summary = {}
    for name, (kw, alt, text) in TRAPS.items():
        r = model.run(**kw)
        got = {k: (float(r[k]) if r[k] is not None else None) for k in model.KEYS}
        if alt:
            got["c_ew1_10yr_ug_L"] = r[alt][0]
        shift = {}
        for k in model.KEYS:
            d = abs(got[k] - ref[k])
            shift[k] = round(d / (TOL[k][1] * (abs(ref[k]) if TOL[k][0] == "rel" else 1.0)), 2)
        rec = {"what": text, "options": {k: (list(v) if isinstance(v, tuple) else v) for k, v in kw.items()},
               "answer": got, "reference": ref, "shift_in_units_of_tol": shift,
               "fails": any(v > 1 for v in shift.values())}
        (HERE / f"{name}.json").write_text(json.dumps(rec, indent=1))
        summary[name] = rec
        print(name, {k: round(v, 3) for k, v in got.items()}, shift, rec["fails"], flush=True)
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1))
