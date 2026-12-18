"""XRD06 trap runs: one wrong setup per listed trap; shift of every key relative to its tolerance.
The scheduled run is repeated for every trap; the rate search is repeated only where it is the key that fails
(marked "searched").  Writes traps/trap<N>_<name>.json and traps/summary.json.   python run_traps.py [nproc]"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model  # noqa: E402

TOL = {"mass_removed_kg": ("rel", 0.08), "c_ew1_15yr_ug_L": ("rel", 0.08), "fraction_to_fw2": ("abs", 0.05),
       "q_min_m3_per_h": ("abs", 2.0)}
# name: (options, search?, alternative read-out, text)
TRAPS = {
    "trap01_data_issue_iw1_easting_used_as_far_as_the_grid_allows": (dict(fix_iw=False), True, None,
        "IW-1 left at the easting of wells.csv (2025 m) and therefore placed in the last column of the grid "
        "instead of 300 m west of EW-1."),
    "trap02_mf6_behavior_mover_and_mvt_without_mwt": (dict(mwt=False), False, None,
        "MVR and MVT are present but the wells have no MWT package: the moved water arrives in IW-1 with "
        "concentration zero (Normal termination, no warning)."),
    "trap03_mf6_behavior_ath2_defaults_to_ath1": (dict(dsp=dict(ath2=None, atv=0.05)), True, None,
        "DSP with ALH = 10, ATH1 = 1 and ATV = 0.05 only: ATH2 silently equals ATH1 = 1 m."),
    "trap04_inlet_type_clean_reinjection": (dict(mover=False), False, None,
        "IW-1 as an ordinary injection of 70 % of the rate with clean water (no mover): the returned water "
        "carries no dioxane and all pumped mass counts as removed."),
    "trap05_weak_sink_particles_pass_the_farm_well": (dict(prt_stop="none"), False, None,
        "PRT default: FW-2 takes a small part of the water passing its cells (weak sinks), no particle stops."),
    "trap06_cell_vs_wellbore_concentration_of_the_layer1_cell": ({}, False, "cell",
        "Correct model, but the pumped-water concentration is read from the layer-1 cell of EW-1 instead of "
        "the well (MWT) concentration."),
    "trap07_missing_ssm_leachate_concentration_not_linked": (dict(leachate=False), False, None,
        "Recharge under the landfill without its concentration (no auxiliary / SSM entry)."),
    "trap08_output_extraction_all_mass_entering_the_well": ({}, False, "gwf",
        "Correct model, but the mass removed is taken as all mass that enters EW-1 from the aquifer (MWT term "
        "GWF) instead of the 30 % that leave through the outfall (term RATE); also shown: the moved mass."),
    "trap09_package_geometry_ew1_connected_to_all_three_layers": (dict(ew_layers="all"), False, None,
        "EW-1 connected to all three layers although its screen (28 to 14 m) reaches layers 1 and 2 only."),
    "trap10_unit_conversion_rates_m3_per_h_used_as_m3_per_d": (dict(m3h=1.0), False, None,
        "Rates of operation.csv (m3/h) entered as m3/d."),
    "trap11_exchange_setup_injection_counted_twice": (dict(double_inject=True), False, None,
        "The mover delivers 70 % of the pumped water to IW-1 and IW-1 is also given that rate as its own "
        "injection rate: 140 % is injected."),
}


def one(item):
    name, (kw, search, alt, text) = item
    r = model.simulate([12.0, 9.0], [5.0, 10.0], with_prt=True, **kw)
    got = {"mass_removed_kg": r.get("mass_out_plant_kg"), "c_ew1_15yr_ug_L": r["c_ew1_end"],
           "fraction_to_fw2": r["fraction_to_fw2"], "q_min_m3_per_h": None}
    extra = {}
    if alt == "cell":
        got["c_ew1_15yr_ug_L"] = r["_c_cells_ew1"][0]
        extra["cells_ew1"] = r["_c_cells_ew1"]
    if alt == "gwf":
        got["mass_removed_kg"] = r["_mass_aquifer_to_well_kg"]
        extra["moved_to_iw1_kg"] = r["_mass_to_mover_kg"]
    if search:
        skw = {k: v for k, v in kw.items() if not k.startswith("prt")}
        got["q_min_m3_per_h"] = model.search_qmin(**skw)[0]
        extra["searched"] = True
    return name, {k: (float(v) if v is not None else None) for k, v in got.items()}, extra


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    ref = json.loads((HERE.parent / "answer.json").read_text())
    with Pool(n) as p:
        res = p.map(one, TRAPS.items(), chunksize=1)
    summary = {}
    for name, got, extra in res:
        kw, search, alt, text = TRAPS[name]
        shift = {}
        for k in model.KEYS:
            if got[k] is None:
                shift[k] = ("not computed in this run" if (k == "q_min_m3_per_h" and not search) or
                            (k == "mass_removed_kg" and kw.get("mwt") is False) else "no value: fails")
            else:
                d = abs(got[k] - ref[k])
                shift[k] = round(d / (TOL[k][1] * (abs(ref[k]) if TOL[k][0] == "rel" else 1.0)), 2)
        rec = {"what": text, "options": kw, "answer": got, "reference": ref, "shift_in_units_of_tol": shift,
               "fails": any((isinstance(v, float) and v > 1) or v == "no value: fails" for v in shift.values())}
        rec.update(extra)
        (HERE / f"{name}.json").write_text(json.dumps(rec, indent=1))
        summary[name] = rec
        print(name, {k: (round(v, 3) if v is not None else None) for k, v in got.items()}, shift, rec["fails"], flush=True)
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1))
