"""MSS02 trap runs: one variant per listed trap; stores trap<n>_<name>.json (shift of every key over its tolerance).
Run on a compute node:  drafts/special_sites/sr <ref/MSS02> <ref/MSS02>/traps/run_traps.py"""
import sys, json
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/MSS02")
import model
from common import scratch, save_trap, clean_binaries, REF, DRAFT

TOL = {"seepage_gpm_per_100ft": ["rel", 0.03], "uplift_head_p1_ft": ["abs", 0.3], "uplift_force_kip_per_ft": ["rel", 0.025]}
ref = model.solve(ws=scratch("MSS02", "t_ref"))


def run(n, name, ttype, desc, v, note=""):
    a = model.solve(v, ws=scratch("MSS02", "t_" + name))
    note2 = (note + " | " if note else "") + (f"head range in the trap run {a['_head_min']:.2f} to {a['_head_max']:.2f} ft; "
            f"MF6 budget discrepancy {a['_budget_pct']} %")
    save_trap("MSS02", n, name, ttype, desc, ref, a, TOL, note=note2)


run(1, "pile_thickness_inches_as_feet", "unit_conversion",
    "Sheet-pile thickness 0.5 in used as 0.5 ft when forming K/thickness (all other conversions right): the pile is "
    "12 times too tight.", dict(hydchr_factor=1.0 / 12.0))
run(2, "hydchr_is_K_not_K_over_thickness", "package_geometry",
    "HFB hydraulic characteristic entered as the pile conductivity (0.00567 ft/d) instead of conductivity divided by "
    "thickness (0.136 per day).", dict(hydchr=model.P["k_pile"] * model.CMS_TO_FTD))
run(3, "angles_without_xt3d", "mf6_behavior",
    "ANGLE1 = 0, ANGLE2 = -25, ANGLE3 = 0 given for the lower unit but no XT3D option: MF6 runs normally, keeps K11 for "
    "horizontal flow and uses an 'effective' vertical K.", dict(xt3d=False))
run(4, "complex_preset_loose_closure", "solver_convergence",
    "IMS left at the COMPLEX preset (head closure 0.1 ft): MF6 reports normal termination after a few iterations of "
    "this 147,200-cell XT3D system, with a water-balance error of 5 %.", dict(ims_kwargs=dict(complexity="COMPLEX")))
# further variants (stored for the record; not counted as separate traps)
run(31, "angles_and_k22_without_xt3d", "mf6_behavior",
    "As trap 3 but K22 also given (= K11): MF6 then uses the directional 'effective' K for horizontal flow as well.",
    dict(xt3d=False, k22=True), note="variant of trap 3")
run(32, "dip_ignored", "mf6_behavior", "No angles and no XT3D (bedding treated as horizontal).",
    dict(no_angles=True, xt3d=False), note="variant of trap 3")
run(33, "dip_sign_reversed_with_xt3d", "mf6_behavior",
    "XT3D with ANGLE2 = +25 (bedding rising downstream).", dict(dip_sign=-1.0),
    note="not a trap: in this design the direction of the dip moves no key beyond its tolerance")
run(21, "pile_in_20_layers", "package_geometry",
    "Barrier placed in the top 20 layers (one layer per foot assumed) instead of the 40 half-foot layers above the "
    "pile toe.", dict(pile_layers=list(range(20))), note="variant of trap 2")
# variant 11: a unit slip in the reported number only (no model run needed)
a = dict(ref); a["seepage_gpm_per_100ft"] = ref["_q_in_ft3_per_d_per_ft"]
save_trap("MSS02", 11, "seepage_reported_in_ft3_per_d_per_ft", "unit_conversion",
          "Seepage left in ft3/d per ft of dam instead of gpm per 100 ft.", ref, a, TOL, note="variant of trap 1")
clean_binaries(DRAFT / "scratch" / "MSS02")
