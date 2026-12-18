"""XRD07 trap runs: one wrong setup per listed trap; shift of every key relative to its tolerance.
Writes traps/trap<N>_<name>.json and traps/summary.json."""
import json
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model  # noqa: E402

TOL = {"c_mwa_30yr_ug_L": ("rel", 0.10), "c_mwc_2yr_ug_L": ("rel", 0.10), "t_mwb_below_10_yr": ("rel", 0.05),
       "mass_degraded_kg": ("rel", 0.03)}
TRAPS = {
    "trap1_mf6_behavior_mst_arrays_without_option_keywords": (dict(mst_keywords=False), None,
        "Decay and sorption arrays in MST without the options FIRST_ORDER_DECAY and SORPTION: warnings in the "
        "listing, Normal termination, no degradation and no retardation."),
    "trap2_mf6_behavior_ath2_defaults_to_ath1": (dict(dsp=dict(ath2=None, atv=0.05)), None,
        "DSP with ALH = 8, ATH1 = 0.8 and ATV = 0.05 only: ATH2 silently equals ATH1 = 0.8 m."),
    "trap3_unit_conversion_half_life_in_days_in_a_model_in_seconds": (dict(half_life_s=3.0 * 365.25), None,
        "Decay rate computed with the half-life in days (ln2 / 1095.75) in a model whose time unit is seconds."),
    "trap4_missing_ssm_recharge_concentration_not_linked": (dict(ssm=False), None,
        "Auxiliary concentration added to the recharge list but no SSM source entry for it."),
    "trap5_inlet_type_footprint_cells_held_at_the_leachate_value": (dict(source="cnc"), None,
        "The six footprint cells are held at 2,000 and then 200 ug/L (CNC) instead of receiving recharge with "
        "that concentration."),
    "trap6_grid_numbering_deep_well_read_in_layer_1": (dict(mwc_layer=1), None,
        "MW-C located by x and y only: the search returns the layer-1 node (the DISU grid has no layer index; the "
        "layer-2 node is 1740 nodes further)."),
    "trap6b_grid_numbering_node_numbers_used_as_zero_based_indices": (dict(node_base=0), None,
        "Node numbers of benzene_2026.csv (counted from 1, as in the MODFLOW files) used directly as 0-based array "
        "indices: the start plume is shifted by one node."),
    "trap7_output_extraction_decay_of_the_dissolved_phase_only": ({}, "_mass_degraded_aqueous_only_kg",
        "Correct model, but the degraded mass is taken from the DECAY-AQUEOUS term alone (DECAY-SORBED left "
        "out); also shown: last rate times 30 years."),
}

if __name__ == "__main__":
    ref = json.loads((HERE.parent / "answer.json").read_text())
    summary = {}
    for name, (kw, alt, text) in TRAPS.items():
        r = model.run(**kw)
        got = {k: r[k] for k in model.KEYS}
        if alt:
            got["mass_degraded_kg"] = r[alt]
        shift = {}
        for k in model.KEYS:
            if got[k] is None:
                shift[k] = "no value (never below the limit): fails"
            else:
                shift[k] = round(abs(got[k] - ref[k]) / (TOL[k][1] * abs(ref[k])), 2)
        rec = {"what": text, "options": kw, "answer": got, "reference": ref, "shift_in_units_of_tol": shift,
               "fails": any(isinstance(v, str) or v > 1 for v in shift.values())}
        if alt:
            rec["also_last_rate_times_30yr_kg"] = r["_mass_degraded_last_rate_times_T_kg"]
        (HERE / f"{name}.json").write_text(json.dumps(rec, indent=1))
        summary[name] = rec
        print(name, {k: (round(v, 3) if v is not None else None) for k, v in got.items()}, shift, rec["fails"], flush=True)
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1))
