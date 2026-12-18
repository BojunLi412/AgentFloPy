"""MSS03 trap runs: one variant per listed trap (numbered as in the record: 1 mf6_behavior, 2 default_values,
3 unit_conversion); stores trap<n>_<name>.json (shift of every key over its tolerance).
    drafts/special_sites/sr <ref/MSS03> <ref/MSS03>/traps/run_traps.py"""
import sys
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/MSS03")
import model
from common import scratch, save_trap, clean_binaries, DRAFT

TOL = {k: ["rel", 0.04] for k in model.KEYS}
ref = model.solve(ws=scratch("MSS03", "t_ref"))


def run(n, name, ttype, desc, v, note=""):
    a = model.solve(v, ws=scratch("MSS03", "t_run"))
    note2 = (note + " | " if note else "") + (f"particles: {a['_n_well']} to the well, {a['_n_brook']} to the brook, "
            f"{a['_n_other']} to neither; PRT status counts {a['_status_counts']}; site A ends at the {a['_site_a_destination']}")
    save_trap("MSS03", n, name, ttype, desc, ref, a, TOL, note=note2)


run(3, "well_rate_m3h_as_m3d", "unit_conversion",
    "Model in metres and days with the well rate 40 m3/h entered as 40 m3/d (recharge and times converted correctly): "
    "the well takes 24 times too little, is no longer a strong sink and captures no particle; site A drains to the brook.",
    dict(q_factor=1.0 / 24.0))
run(2, "tracking_stops_after_1_day_step", "default_values",
    "Steady-state run with the usual single 1-day time step and without EXTEND_TRACKING: PRT stops every particle at "
    "the end of the time step (status 10), none has reached an outlet.", dict(extend=False))
run(1, "recharge_without_iflowface", "mf6_behavior",
    "Recharge package without the auxiliary variable IFLOWFACE: PRT treats the recharge as a source inside the cell, "
    "the vertical velocity at the water table is zero and the particles creep along the top of the sand.",
    dict(iflowface=False))
# further variants (for the record; not counted as separate traps)
run(21, "tracking_stops_after_50_years", "default_values",
    "No EXTEND_TRACKING, one steady-state period of 50 years: 692 particles are cut off, the medians of the rest are "
    "biased low.", dict(extend=False, perlen_d=50 * model.YEAR), note="variant of trap 2")
run(22, "tracking_stops_after_100_years", "default_values",
    "No EXTEND_TRACKING, one steady-state period of 100 years.", dict(extend=False, perlen_d=100 * model.YEAR),
    note="variant of trap 2 (71 particles cut off; stays inside the tolerance)")
run(11, "no_iflowface_release_at_mid_height", "mf6_behavior",
    "Recharge without IFLOWFACE and particles released at mid-height of the saturated top cell.",
    dict(iflowface=False, zrel_local=0.5), note="variant of trap 1")
run(41, "top_layer_left_confined", "default_values",
    "Top layer left at the default cell type 0 (confined): transmissivity and flow cross-section use the full 25 m.",
    dict(confined_top=True), note="not listed as a trap (the text says the sand is unconfined); kept for information")
clean_binaries(DRAFT / "scratch" / "MSS03" / "t_ref", DRAFT / "scratch" / "MSS03" / "t_run")
