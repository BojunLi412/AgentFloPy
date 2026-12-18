"""XSS14: one run per listed trap (and a few extra runs for information).  Writes trap<n>_<name>.json.

Run on a compute node:  drafts/special_sites/sr tasks/coverage_94/ref/XSS14/traps run_traps.py
"""
import json, sys
from pathlib import Path
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import REF, scratch, save_trap, shifts
import model as M

TID = "XSS14"
TOL = {"age_mw3_yr": ["rel", 0.03], "age_mw9_yr": ["rel", 0.03], "age_mw10_yr": ["rel", 0.03],
       "mean_age_warm_springs_yr": ["rel", 0.03], "playa_et_m3_per_yr": ["rel", 0.02]}

if __name__ == "__main__":
    ref = json.loads((REF / TID / "answer.json").read_text())
    check = M.solve({}, ws=scratch(TID, "trap_ref"))
    assert all(abs(check[k] / ref[k] - 1) < 1e-9 for k in ref), "answer.json is not the current reference"

    def run(variant, name):
        a = M.solve(variant, ws=scratch(TID, f"trap_{name}"))
        return a, dict(M.solve.last["info"])

    # 1 mf6_behavior: transport is always transient; the age is capped by the elapsed time
    a, i = run(dict(perlen=1.0e5, nstp=200, tsmult=1.0), "t1_100000yr")
    extra = {}
    for nm, var in (("delivered_tdis_1yr", dict(perlen=1.0, nstp=1, tsmult=1.0)),
                    ("50000yr_100steps", dict(perlen=5.0e4, nstp=100, tsmult=1.0)),
                    ("200000yr_200steps", dict(perlen=2.0e5, nstp=200, tsmult=1.0))):
        b, _ = run(var, "t1_" + nm)
        extra[nm] = {k: round(v["ratio"], 2) for k, v in shifts(ref, b, TOL).items()}
    save_trap(TID, 1, "run_too_short", "mf6_behavior",
              "GWT has no steady-state option: a steady flow period does not give steady ages, the age cannot exceed the "
              "elapsed time. Trap run: 100 000 yr in 200 steps (more than ten times the inflow age), which still leaves "
              "the old water at MW-9 short of its steady-state age.", ref, a, TOL,
              note="shift/tol of other run lengths: " + json.dumps(extra))

    # 2 mf6_behavior: vertical transverse dispersivity of horizontally flowing water is ATH2, not ATV
    a, i = run(dict(ath2=False), "t2_ath2")
    save_trap(TID, 2, "atv_instead_of_ath2", "mf6_behavior",
              "alpha_TV given as ATV only (ALH 200, ATH1 20, ATV 2): MF6 then sets ATH2 = ATH1 = 20 m, so the vertical "
              "spreading of the (horizontally flowing) water uses the horizontal transverse dispersivity.", ref, a, TOL)

    # 3 inlet_type: fixed-age cells instead of an age carried by the inflowing water
    a, i = run(dict(inflow="cnc"), "t3_cnc")
    b, _ = run(dict(inflow="none"), "t3_none")
    save_trap(TID, 3, "inflow_age_as_fixed_concentration", "inlet_type",
              "The 9000-yr age of the northern inflow imposed as a constant concentration in the 18 boundary cells "
              "(CNC) instead of being given to the inflowing water (SSM with an auxiliary variable of the GHB package): "
              "the boundary cells also receive recharge and leakage, which a fixed value ignores.", ref, a, TOL,
              note="for information, inflow left at the default age 0 (no SSM entry): shift/tol " +
                   json.dumps({k: round(v["ratio"], 1) for k, v in shifts(ref, b, TOL).items()}))

    # 4 grid_numbering: DISU nodes of the sampled wells
    a, i = run(dict(locate="top"), "t4_top")
    b, _ = run(dict(locate="layered"), "t4_layered")
    save_trap(TID, 4, "well_node_from_plan_position_only", "grid_numbering",
              "The well is assigned to the first (uppermost) node whose polygon contains (x, y) instead of the node "
              "that also contains the screen elevation; on this DISU grid the nodes are not regular layers "
              "(2796 nodes over 742 plan positions).", ref, a, TOL,
              note="for information, regular-layer arithmetic (node = top node + k x number of top-layer nodes): shift/tol " +
                   json.dumps({k: round(v["ratio"], 1) for k, v in shifts(ref, b, TOL).items()}))

    # 5 solver_convergence: the delivered closure criteria kept for the run without wells
    a, i5 = run(dict(ims="delivered", route="fmi"), "t5_ims_fmi")
    b, ib = run(dict(ims="delivered", perlen=1.0e12, nstp=1, tsmult=1.0), "t5_ims_1step")
    c, ic = run(dict(ims="delivered"), "t5_ims_40steps")
    save_trap(TID, 5, "delivered_closure_criteria", "solver_convergence",
              "Flow solved once with the delivered closure criteria (OUTER_DVCLOSE 0.5 m, INNER_DVCLOSE 0.25 m, "
              "INNER_RCLOSE 2e5 m3/yr) after the wells are removed: normal termination after 3 outer iterations with a "
              f"budget discrepancy of {i5['flow_budget_discrepancy_percent']} % (the delivered run with wells starts from "
              "its own solution and shows 0.00 %).", ref, a, TOL,
              note="route: flow run first, transport from the saved budget (FMI). One simulation with a single long step: shift/tol " +
                   json.dumps({k: round(v["ratio"], 2) for k, v in shifts(ref, b, TOL).items()}) +
                   f" (discrepancy {ib['flow_budget_discrepancy_percent']} %). One simulation with 40 time steps: shift/tol " +
                   json.dumps({k: round(v["ratio"], 3) for k, v in shifts(ref, c, TOL).items()}) +
                   " (the flow solution is refined a little in every step, so this route does not show the trap).")

    # 6 existing_model_setting: the irrigation wells of the delivered present-day model
    a, i = run(dict(remove_wells=False), "t6_wells")
    save_trap(TID, 6, "present_day_wells_kept", "existing_model_setting",
              "The delivered model is the present-day model with 3.4e6 m3/yr of irrigation pumping (WEL package); the "
              "request asks for the natural flow system. Trap run: wells left in.", ref, a, TOL)
    # 7 missing_ssm: the inflow age never reaches the transport model
    a, i = run(dict(inflow="none"), "t7_no_ssm")
    save_trap(TID, 7, "inflow_age_not_in_ssm", "missing_ssm",
              "The northern inflow has no entry in the SSM sources (for example the auxiliary variable is added to the "
              "GHB package but not named in SSM): MF6 then lets the inflow enter with age 0 without any message.",
              ref, a, TOL)

    # 8 output_extraction: playa ET is not the EVT total of the budget
    a, i = run(dict(et_all=True), "t8_et_all")
    save_trap(TID, 8, "evt_total_instead_of_playa", "output_extraction",
              "Playa ET read as the EVT total of the flow budget (listing or all EVT cells): the EVT package also holds "
              "the 46 phreatophyte cells; the playa is the 60 cells with the boundname playa.", ref, a, TOL)
    from common import clean_binaries, DRAFT
    clean_binaries(DRAFT / "scratch" / TID)
