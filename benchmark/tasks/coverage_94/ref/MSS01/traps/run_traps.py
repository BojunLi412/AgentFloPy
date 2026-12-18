"""MSS01 trap runs: one variant per listed trap; stores trap<n>_<name>.json (shift of every key over its tolerance).
Run on a compute node:  drafts/special_sites/sr <ref/MSS01> <ref/MSS01>/traps/run_traps.py"""
import sys, json
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/MSS01")
import model
from common import scratch, save_trap, clean_binaries, REF, DRAFT

TOL = {"water_table_upper_sand_at_house_m": ["abs", 0.05], "water_level_pit_centre_m": ["abs", 0.35],
       "leakage_through_silt_L_per_s": ["rel", 0.02]}
ref = model.solve(ws=scratch("MSS01", "t_ref"))


def run(n, name, ttype, desc, v, note=""):
    try:
        a = model.solve(v, ws=scratch("MSS01", "t_" + name))
    except Exception as e:
        print(f"[trap {n} {name}] RUN FAILED: {str(e)[-300:]}")
        (REF / "MSS01" / "traps" / f"trap{n}_{name}.json").write_text(json.dumps(
            {"task": "MSS01", "trap": n, "name": name, "trap_type": ttype, "description": desc,
             "run_failed": str(e)[-600:], "note": note}, indent=1))
        return
    note2 = note + f" | state: dry cells outside ring by layer {a['_ndry_outside_ring']}, " \
                   f"min saturated thickness upper sand outside ring {a['_min_sat_upper_sand_outside']:.2f} m"
    save_trap("MSS01", n, name, ttype, desc, ref, a, TOL, note=note2)


run(1, "rates_not_converted", "unit_conversion",
    "Model built in metres and days (K multiplied by 86400) but the well rate 6.5 L/s entered as 0.0065 (m3/s) "
    "without converting it to m3/d: the wells take 86400 times too little.",
    dict(time_factor=86400.0, q_factor=1.0 / 86400.0))
run(2, "piles_stop_at_silt", "package_geometry",
    "Barrier placed only in the upper sand and the silt (model layers 1-2) instead of every layer above the pile "
    "toe at -24 m (layers 1-3): the lower sand is not cut off above the toe.",
    dict(hfb_layers=[0, 1]))
run(3, "newton_no_perched", "mf6_behavior",
    "NEWTON formulation (PERCHED cannot be combined with it): seepage through the silt stays driven by the head of "
    "the lower sand although that head is below the base of the silt.",
    dict(newton=True))
# further variants of the same traps (stored for the record; not counted as separate traps)
run(31, "standard_no_perched", "mf6_behavior",
    "Standard formulation without the PERCHED option (the default).", dict(perched=False),
    note="variant of trap 3")
run(32, "newton_all_convertible", "mf6_behavior",
    "NEWTON with every layer convertible.", dict(newton=True, icelltype=[1, 1, 1, 1]), note="variant of trap 3")
run(11, "rates_as_m3_per_d", "unit_conversion",
    "Days model, 6.5 L/s entered as 6.5 m3/d.", dict(time_factor=86400.0, q_factor=1.0 / 86.4), note="variant of trap 1")
run(21, "piles_full_depth", "package_geometry",
    "Barrier in all four layers (the piles are taken to cut the whole lower sand).", dict(hfb_layers=[0, 1, 2, 3]),
    note="variant of trap 2; the enclosed block has no inflow and the run cannot deliver the pumping")
clean_binaries(DRAFT / "scratch" / "MSS01")
