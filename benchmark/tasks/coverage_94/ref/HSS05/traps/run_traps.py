"""HSS05 trap runs: one variant of the reference per listed trap (plus side variants kept in the note).
    sr <scratch dir> ref/HSS05/traps/run_traps.py        -> traps/trap<n>_<name>.json"""
import json, sys
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/HSS05")
from common import REF, save_trap, shifts, clean_binaries, DRAFT
import model

K, TOL = model.KEYS, model.TOL
ref = json.loads((REF / "HSS05" / "answer.json").read_text())


def run(name, variant):
    a = model.solve({**variant, "name": "trap_" + name})
    return {k: a[k] for k in K}


def side(name, variant):
    a = run(name, variant)
    s = shifts(ref, a, TOL)
    return f"{name}: " + ", ".join(f"{k} {a[k]:.4f} ({s[k]['ratio']:.1f} tol)" for k in K)


# 1 mf6_behavior: plain rectangular reach = wide-channel Manning (no wall friction)
save_trap("HSS05", 1, "sfr_plain_reach", "mf6_behavior",
          "Collector channel entered as a plain SFR reach (RWID = 3 ft, no cross-section table): MF6 then takes the "
          "wetted perimeter as the width only, so the wall friction of the narrow channel is ignored.",
          ref, run("plain_reach", {"xsec": False}), TOL)
# 2 unit_conversion: Manning constant for feet and hours
note = side("no_conversion_at_all", {"manning": "none"})
save_trap("HSS05", 2, "manning_units", "unit_conversion",
          "Manning's equation with the time conversion only (3600 s per hour) and no length conversion for feet "
          "(the factor 1.486 is missing); with no conversion at all the stage is absurd (see note).",
          ref, run("manning_time_only", {"manning": "time_only"}), TOL, note=note)
# 3 time_discretization: hydrograph as steps
note = "; ".join([side("value_at_end_of_interval", {"stage": "step_end"}),
                  side("one_time_step_per_record_linear_stage", {"one_step_per_record": True})])
save_trap("HSS05", 3, "stage_as_steps", "time_discretization",
          "River stage held constant over each interval of the hydrograph table (one stress period per record with "
          "the value at the start of the interval) instead of varying linearly in time.",
          ref, run("step_start", {"stage": "step_start"}), TOL, note=note)
# 4 time_discretization (the request states the maximum step): ATS has no accuracy control
note = side("dtmax_2h_everywhere", {"dtmax": (2.0, 2.0)})
save_trap("HSS05", 4, "ats_without_cap", "time_discretization",
          "Adaptive time stepping trusted to follow the flood by itself: DTMAX left at the period length. MF6 only "
          "shortens a step when the solver struggles; otherwise the step doubles every step whatever the heads do.",
          ref, run("ats_no_cap", {"dtmax": (48.0, 192.0)}), TOL, note=note)
# 5 package_geometry: partial penetration of the screens
note = side("screens_in_layers_1-2_only", {"screen_layers": (1, 2)})
save_trap("HSS05", 5, "screens_all_layers", "package_geometry",
          "Relief wells connected to all eight sand layers instead of the screened interval (0 to -40 ft, layers 1-4).",
          ref, run("screen_all", {"screen_layers": (1, 2, 3, 4, 5, 6, 7, 8)}), TOL, note=note)
# 6 output_extraction: volume from unequal time steps
save_trap("HSS05", 6, "volume_unweighted", "output_extraction",
          "Event volume taken as the plain average of the saved well rates times 240 h, although the saved steps are "
          "0.25 h long in the first 48 h and 2 h long afterwards.",
          ref, run("vol_unweighted", {"volume": "unweighted"}), TOL)
# 7 cell_vs_wellbore: wells as head-dependent outlets on the cells
save_trap("HSS05", 7, "wells_as_cell_drains", "cell_vs_wellbore",
          "Relief wells entered as drains on the screened cells (outlet level 11 ft, the outlet-loss conductance shared "
          "by the four cells) with no well-bore: the radial head loss between a 50-ft cell and a 0.5-ft well is lost.",
          ref, run("drn_wells", {"drn_wells": True}), TOL)
clean_binaries(DRAFT / "scratch" / "HSS05")
