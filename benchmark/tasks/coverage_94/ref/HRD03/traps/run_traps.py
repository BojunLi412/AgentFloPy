"""HRD03 trap runs: one wrong setup per listed trap; shift of every key relative to its tolerance.
Writes traps/trap<N>_<name>.json and traps/summary.json."""
import json
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model  # noqa: E402

TOL = {"capture_fraction_gate": ("abs", 0.05), "median_gate_residence_d": ("rel", 0.05),
       "gate_flow_m3_d": ("rel", 0.03), "conc_mp3_ug_L": ("rel", 0.15)}
TRAPS = {
    "trap1_package_geometry_gate_side_walls_missing": (
        dict(walls=("wing_south", "wing_north")),
        "Barriers only on the two wings; the two 4 m side walls of the gate box are not entered."),
    "trap1b_package_geometry_no_barriers_found": (
        dict(walls=()), "No barrier face is found on the quadtree grid (walls not represented)."),
    "trap2_unit_conversion_gate_K_in_m_per_s": (
        dict(k_gate=5.0e-4), "Gate conductivity 5e-4 (m/s) entered unchanged in a model that works in m/d."),
    "trap3_default_values_gate_porosity_not_set": (
        dict(poro_gate_prt=model.PORO_AQ, poro_gate_gwt=model.PORO_AQ),
        "The gate cells keep the aquifer porosity 0.30 in the PRT (MIP) and GWT (MST) models; only K is changed."),
    "trap4_mf6_behavior_decay_array_without_keyword": (
        dict(decay_keyword=False),
        "DECAY array given in MST without the FIRST_ORDER_DECAY option: warning in the listing, no degradation."),
    "trap5_existing_model_setting_1day_period_ends_the_tracking": (
        dict(extend=False, tdis=(1.0, 1), with_gwt=False),
        "Particles tracked in the handed-over 1-day steady period without EXTEND_TRACKING: all stop after 1 day."),
}

if __name__ == "__main__":
    ref = json.loads((HERE.parent / "answer.json").read_text())
    summary = {}
    for name, (kw, text) in TRAPS.items():
        r = model.run(strict=False, **kw)
        got = {k: r[k] for k in model.KEYS}
        shift = {}
        for k in model.KEYS:
            if got[k] is None:
                shift[k] = "not computed in this run" if (k == "conc_mp3_ug_L" and kw.get("with_gwt") is False) \
                    else "no value (no particle passes the gate): fails"
            else:
                d = abs(got[k] - ref[k])
                shift[k] = round(d / (TOL[k][1] * (abs(ref[k]) if TOL[k][0] == "rel" else 1.0)), 2)
        rec = {"what": text, "options": {k: (list(v) if isinstance(v, tuple) else v) for k, v in kw.items()},
               "answer": got, "reference": ref, "shift_in_units_of_tol": shift,
               "fails": any((isinstance(v, str) and v.startswith("no value")) or (isinstance(v, float) and v > 1)
                            for v in shift.values())}
        if r.get("_gwt_warnings"):
            rec["listing_warnings"] = r["_gwt_warnings"]
        (HERE / f"{name}.json").write_text(json.dumps(rec, indent=1))
        summary[name] = rec
        print(name, {k: (round(v, 4) if v is not None else None) for k, v in got.items()}, shift, rec["fails"], flush=True)
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1))
