"""XRD04 trap runs: one wrong setup per listed trap; shift of every key relative to its tolerance.
Writes traps/trap<N>_<name>.json and traps/summary.json."""
import json
import sys
from multiprocessing import Pool
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model  # noqa: E402

TOL = {"mass_removed_kg": ("rel", 0.05), "mass_left_at_shutdown_kg": ("rel", 0.03), "c_ew1_shutdown_ug_L": ("rel", 0.08),
       "c_ew1_rebound_peak_ug_L": ("rel", 0.08), "t_compliance_yr": ("abs", 0.5)}
TRAPS = {
    "trap1_mf6_behavior_cim_default_zero": (dict(set_cim=False), None,
        "CIM not given in the IST package: the matrix starts clean (MF6 default 0)."),
    "trap2_mf6_behavior_bulk_porosities_entered_as_domain_values": (
        dict(mst_poro=0.008, ist_poro=0.22, ist_rhob=2100.0, f_im=0.992), None,
        "MST porosity 0.008, IST porosity 0.22 and bulk density 2100 entered directly with VOLFRAC 0.992 "
        "(the most favourable naive choice): the fracture storage becomes 0.008 x 0.008."),
    "trap2b_mf6_behavior_bulk_porosities_volfrac_0.5": (
        dict(mst_poro=0.008, ist_poro=0.22, ist_rhob=2100.0, f_im=0.5), None, "Same with VOLFRAC 0.5."),
    "trap2c_mf6_behavior_bulk_porosities_volfrac_0.22": (
        dict(mst_poro=0.008, ist_poro=0.22, ist_rhob=2100.0, f_im=0.22), None,
        "Same with VOLFRAC 0.22 (the matrix porosity mistaken for the volume fraction)."),
    "trap3_mf6_behavior_well_not_switched_off": (dict(shutoff=False), None,
        "No (empty) WEL PERIOD block for the time after shutdown: the last pumping rate stays in force."),
    "trap4_unit_conversion_transfer_rate_per_year_used_per_day": (dict(zeta=0.005), None,
        "Mass-transfer coefficient 0.005 (per year) entered in a model that runs in days."),
    "trap5_grid_numbering_plume_table_read_in_file_order": (dict(flip=False), None,
        "tce_2025.csv (south row first) reshaped straight into the MF6 array (north row first): plume mirrored."),
    "trap6_output_extraction_mass_left_from_fracture_water_only": ({}, "_mass_left_fracture_water_only_kg",
        "Correct model, but the mass left is computed from the saved (fracture-water) concentration and the "
        "fracture porosity only; also shown: fracture + matrix pore water without the sorbed mass."),
}


def one(item):
    name, (kw, alt, text) = item
    return name, model.run(**kw)


if __name__ == "__main__":
    ref = json.loads((HERE.parent / "answer.json").read_text())
    with Pool(2) as p:
        res = dict(p.map(one, TRAPS.items(), chunksize=1))
    summary = {}
    for name, (kw, alt, text) in TRAPS.items():
        r = res[name]
        got = {k: (float(r[k]) if r[k] is not None else None) for k in model.KEYS}
        if alt:
            got["mass_left_at_shutdown_kg"] = r[alt]
        shift = {}
        for k in model.KEYS:
            if ref[k] is None:
                shift[k] = "correct (null)" if got[k] is None else f"gives {got[k]:.2f} where no value exists: fails"
            else:
                d = abs(got[k] - ref[k])
                shift[k] = round(d / (TOL[k][1] * (abs(ref[k]) if TOL[k][0] == "rel" else 1.0)), 2)
        rec = {"what": text, "options": kw, "answer": got, "reference": ref, "shift_in_units_of_tol": shift,
               "fails": any((isinstance(v, str) and v.endswith("fails")) or (isinstance(v, float) and v > 1)
                            for v in shift.values())}
        if alt:
            rec["also_without_sorbed_kg"] = r["_mass_left_without_sorbed_kg"]
        (HERE / f"{name}.json").write_text(json.dumps(rec, indent=1))
        summary[name] = rec
        print(name, {k: (round(v, 2) if v is not None else None) for k, v in got.items()}, shift, rec["fails"], flush=True)
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1))
