"""XSS10 trap runs: one variant of the reference per listed trap (side variants in the note).
    sr <scratch dir> ref/XSS10/traps/run_traps.py        -> traps/trap<n>_<name>.json"""
import json, sys
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/XSS10")
from common import REF, save_trap, shifts, clean_binaries, DRAFT
import model

K, TOL = model.KEYS, model.TOL
ref = json.loads((REF / "XSS10" / "answer.json").read_text())


def run(name, variant):
    a = model.solve({**variant, "name": "trap_" + name})
    return {k: a[k] for k in K}


def side(name, variant):
    a = run(name, variant)
    s = shifts(ref, a, TOL)
    f = lambda x: "null" if x is None else f"{x:.3f}"
    g = lambda x: "-" if x is None else ("inf" if x == float("inf") else f"{x:.1f}")
    return f"{name}: " + ", ".join(f"{k} {f(a[k])} ({g(s[k]['ratio'])} tol)" for k in K)


save_trap("XSS10", 1, "tvk_k_only", "mf6_behavior",
          "Curtain cells changed with a TVK entry for K alone: K22 and K33 keep the absolute values NPF derived from "
          "the delivered ratios, so the conductance across the curtain (y direction) does not change at all.",
          ref, run("tvk_k_only", {"tvk": "k_only"}), TOL)
save_trap("XSS10", 2, "tvk_absolute_k22", "mf6_behavior",
          "TVK entries K22 = K33 = grout conductivity in m/s although the NPF package has K22OVERK / K33OVERK: MF6 reads "
          "them as ratios and multiplies by K, the curtain becomes practically impervious (about 1e-14 m/s) and PZ-A "
          "falls below 280 m, so a day is reported where the answer is null.",
          ref, run("tvk_absolute", {"tvk": "absolute"}), TOL)
save_trap("XSS10", 3, "parent_cells_left_active", "exchange_setup",
          "Child model and exchange added but the valley cells inside the block (rows 15-22, columns 9-32, layers 1-3) "
          "left active: two overlapping flow paths, one of them without curtain and drains.",
          ref, run("overlap", {"overlap": True}), TOL)
note = side("ihc_1_for_all_horizontal_connections", {"exg_ihc1": True}) + "; " + side("no_ghost_nodes", {"gnc": False})
save_trap("XSS10", 4, "exchange_angldegx_zero", "exchange_setup",
          "MF6 stops unless the exchange has the auxiliary column ANGLDEGX (the valley model is anisotropic); filled "
          "with zeros, every horizontal connection is computed with K, also on the north and south faces where "
          "K22 = 0.3 K applies.",
          ref, run("exg_angle0", {"exg_angle0": True}), TOL, note=note)
note = "; ".join([side("7_day_periods", {"tvk_period_days": 7}), side("daily_steps_in_the_flood", {"flood_dtmax_s": 86400.0})])
save_trap("XSS10", 5, "tvk_coarse_periods", "time_discretization",
          "TVK changes act from the start of a stress period only: with 10-day stress periods the closure panel P4 "
          "(day 43) becomes effective on day 50, so the head on day 45 is still the pre-closure one.",
          ref, run("tvk_10d", {"tvk_period_days": 10}), TOL, note=note)
note = side("1_Lugeon_taken_as_1e-7_m_per_s", {"lugeon": 1.0e-7})
save_trap("XSS10", 6, "days_as_seconds", "unit_conversion",
          "The delivered model runs in seconds: period lengths, panel days and the reservoir record entered in days "
          "without conversion make the whole schedule last 60 s; storage then hides the effect of the curtain and of the flood.",
          ref, run("time_as_days", {"time_as_days": True}), TOL, note=note)
note = side("panel_depth_with_valley_layer_numbers", {"parent_layers_for_panels": True})
save_trap("XSS10", 7, "child_rows_from_south", "grid_numbering",
          "Curtain, drains and piezometers placed in the child with rows counted from its southern edge (northing "
          "minus origin) instead of from the north: everything is mirrored about the middle of the block.",
          ref, run("row_from_south", {"row_from_south": True}), TOL, note=note)
save_trap("XSS10", 8, "storage_left_steady", "existing_model_setting",
          "The delivered STO package says STEADY-STATE for period 1 and that keyword persists: without TRANSIENT from "
          "period 2 on (in both models) every step is a steady state and the flood peak at PZ-B comes out too high.",
          ref, run("steady", {"steady": True}), TOL)
clean_binaries(DRAFT / "scratch" / "XSS10")
