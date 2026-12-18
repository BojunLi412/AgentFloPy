"""HRD02 trap runs: one wrong setup per listed trap, the full workflow (search included) for each.
Writes traps/trap<N>_<name>.json and traps/summary.json."""
import json
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model  # noqa: E402

TOL = {"q_min_gpm": ("abs", 2.5), "capture_fraction_6gpm": ("abs", 0.06), "median_travel_time_20gpm_yr": ("rel", 0.05)}
TRAPS = {
    "trap1_unit_conversion_meinzer_units_not_converted": (
        dict(kh=[300.0, 300.0, 11.0, 9425.0 / 28.0]),
        "K = 300 and 11 gpd/ft2 and T = 9425 gpd/ft used as ft/d and ft2/d (no division by 7.48 gal/ft3)."),
    "trap2_package_geometry_wall_in_all_four_layers": (
        dict(wall_layers=(1, 2, 3, 4)),
        "The barrier is entered in every layer instead of layers 1-2 only (it ends at elevation 72 ft)."),
    "trap2b_package_geometry_wall_in_layer_1_only": (
        dict(wall_layers=(1,)), "The barrier is entered in layer 1 only."),
    "trap3_weak_sink_drain_as_distributed_sink": (
        dict(iflowface=False),
        "No IFLOWFACE: drain, river and recharge are distributed over the cell volume, drain cells are weak sinks "
        "and particles pass through them (PRT default)."),
    "trap3b_weak_sink_stop_at_weak_sink": (
        dict(iflowface=False, stop_weak=True),
        "No IFLOWFACE and STOP_AT_WEAK_SINK: every particle that enters a flowing drain cell stops there."),
    "trap4_mf6_behavior_tracking_ends_with_the_simulation_10yr": (
        dict(extend=False, perlen=3650.0),
        "Steady stress period of 3650 d without EXTEND_TRACKING: particles still under way at the end of the "
        "simulation are not captured."),
    "trap4b_mf6_behavior_tracking_ends_with_the_simulation_1d": (
        dict(extend=False, perlen=1.0), "Steady stress period of 1 d without EXTEND_TRACKING."),
}

if __name__ == "__main__":
    ref = json.loads((HERE.parent / "answer.json").read_text())
    summary = {}
    for name, (kw, text) in TRAPS.items():
        a = model.answers(**kw)
        got = {k: a[k] for k in model.KEYS}
        shift = {}
        for k in model.KEYS:
            if got[k] is None:
                shift[k] = "no value (no rate up to 40 gpm captures all / no captured particle): fails"
            else:
                d = abs(got[k] - ref[k])
                shift[k] = round(d / (TOL[k][1] * (abs(ref[k]) if TOL[k][0] == "rel" else 1.0)), 2)
        rec = {"what": text, "options": {k: (list(v) if isinstance(v, tuple) else v) for k, v in kw.items()},
               "answer": got, "reference": ref, "shift_in_units_of_tol": shift,
               "captured_at_20gpm": a["_captured_20gpm"],
               "fails": any((not isinstance(v, float)) or v > 1 for v in shift.values())}
        (HERE / f"{name}.json").write_text(json.dumps(rec, indent=1))
        summary[name] = rec
        print(name, got, shift, rec["fails"], flush=True)
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1))
