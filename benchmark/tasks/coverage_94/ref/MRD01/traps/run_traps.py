"""MRD01 trap runs: one wrong setup per listed trap; shift of every key relative to its tolerance.
Writes traps/trap<N>_<name>.json and traps/summary.json."""
import json
import sys
from multiprocessing import Pool
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model  # noqa: E402

TOL = {"mass_removed_kg": ("rel", 0.05), "conc_mw4_start_ug_L": ("rel", 0.05), "t_below_limit_yr": ("rel", 0.10)}
TRAPS = {
    "trap1_inlet_type_lagoon_as_constant_concentration": (dict(source="cnc"), None,
        "The lagoon cells are held at 20 mg/L (CNC) instead of receiving 12 m3/d of leakage at 20 mg/L."),
    "trap2_unit_conversion_kd_L_per_kg_with_density_kg_per_m3": (dict(kd=0.10), None,
        "Kd = 0.10 (L/kg) entered unchanged next to a bulk density of 1700 kg/m3, so R = 681 instead of 1.68."),
    "trap3_output_extraction_last_rate_times_duration": ({}, "_last_rate_times_T_kg",
        "Correct model, but the mass removed is taken as the mass rate of the last time step times 3650 d "
        "(also shown: all sinks of the model instead of the well alone)."),
    "trap4_mf6_behavior_mst_arrays_without_option_keywords": (dict(mst_keywords=False), None,
        "DECAY, DECAY_SORBED, BULK_DENSITY and DISTCOEF are given in the MST GRIDDATA block but the options "
        "FIRST_ORDER_DECAY and SORPTION are missing: MF6 prints warnings in the listing file, ignores the arrays "
        "and ends with Normal termination (no degradation, no retardation)."),
}


def one(item):
    name, (kw, alt, text) = item
    r = model.run(**kw)
    return name, {k: (v if isinstance(v, list) else float(v) if v is not None else None) for k, v in r.items()}


if __name__ == "__main__":
    ref = json.loads((HERE.parent / "answer.json").read_text())
    with Pool(2) as p:
        res = dict(p.map(one, TRAPS.items(), chunksize=1))
    summary = {}
    for name, (kw, alt, text) in TRAPS.items():
        r = res[name]
        got = {k: r[k] for k in model.KEYS}
        if alt:
            got["mass_removed_kg"] = r[alt]
        shift = {}
        for k in model.KEYS:
            if got[k] is None:
                shift[k] = "no value (never below the limit / not defined): fails"
            else:
                shift[k] = round(abs(got[k] - ref[k]) / (TOL[k][1] * abs(ref[k])), 2)
        rec = {"what": text, "options": kw, "answer": got, "reference": ref, "shift_in_units_of_tol": shift,
               "fails": any((not isinstance(v, float)) or v > 1 for v in shift.values())}
        if alt:
            rec["also_all_sinks_kg"] = r["_all_sinks_kg"]
        if r.get("_listing_warnings"):
            rec["listing_warnings"] = r["_listing_warnings"]
        (HERE / f"{name}.json").write_text(json.dumps(rec, indent=1))
        summary[name] = rec
        print(name, got, shift, rec["fails"])
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1))
