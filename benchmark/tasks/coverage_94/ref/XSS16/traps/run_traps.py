"""XSS16 trap runs: one variant of the reference per listed trap (plus the sibling variants of a trap).

    python run_traps.py        (about 6 minutes on two cores; run it through drafts/special_sites/sr)

Writes trap<n>_<name>.json with the shift of every key over its tolerance (common.save_trap)."""
import json, sys, time
from multiprocessing import Pool
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/XSS16")
from common import REF, scratch, save_trap, clean_binaries
import model as M

TID = "XSS16"
TRAPS = [
    (1, "evt_takes_chloride_no_ssm_entry", "mf6_behavior", {"evt": "none"},
     "The array-based EVT package is given no concentration in SSM: MF6 then removes the transpired water at the "
     "concentration of the cell, so the phreatophytes export chloride instead of leaving it behind."),
    (1, "evt_takes_chloride_aux_not_mixed", "mf6_behavior", {"evt": "aux"},
     "EVT gets an auxiliary concentration of 0 but is listed in SSM with AUX instead of AUXMIXED (or an SPC file "
     "without MIXED): for a sink the auxiliary value is ignored and the water still leaves at the cell concentration."),
    (2, "drain_budget_without_the_moved_part", "mf6_behavior", {"drn_budget": "drn_only"},
     "With the mover active MF6 splits the drain package's budget into DRN (water not moved) and DRN-TO-MVR "
     "(water moved to the pond), in the flow budget and in the transport budget; only the DRN entry is read."),
    (2, "drain_budget_only_the_moved_part", "mf6_behavior", {"drn_budget": "mvr_only"},
     "Only the DRN-TO-MVR entry (or the FROM-MVR term of the pond, or the MVT budget) is taken as the seepage load."),
    (3, "separate_transport_run_without_mover_file", "mf6_behavior", {"coupling": "fmi_nomover"},
     "Transport run as a separate simulation that reads the flow budget files (FMI) without the GWFMOVER file and "
     "the MVT package: MF6 runs without any message and the moved seepage water enters the pond with no chloride."),
    (4, "rain_chloride_missing_on_upland_infiltration", "default_values", {"rain_uzt": False},
     "The rain chloride is not entered as INFILTRATION concentration in UZT: the default is 0."),
    (4, "rain_chloride_missing_on_pond_rainfall", "default_values", {"rain_lkt": False},
     "The rain chloride is not entered as RAINFALL concentration in LKT: the default is 0."),
    (4, "rain_chloride_missing_on_fringe_recharge", "default_values", {"rain_rch": False},
     "The array-based recharge of the fringe is given no concentration in SSM: the rain enters with 0."),
    (5, "report_cell_off_by_one", "grid_numbering", {"index_shift": 1},
     "The piezometer cells are found on the Voronoi grid but the cell number is used with the wrong base (MF6 files "
     "count from 1, FloPy arrays from 0): the value of the next cell number is read, which is an unrelated cell."),
    (6, "one_time_step_per_month", "existing_model_setting", {"nstp": "delivered"},
     "The time stepping of the delivered model (one step per month) is kept."),
    (7, "delivered_solver_closure", "solver_convergence", {"ims": "delivered"},
     "The solver settings of the delivered model (OUTER_DVCLOSE and INNER_DVCLOSE 0.01 m, RCLOSE 1 m3/d) are kept "
     "(with daily time steps): every step is accepted after two outer iterations with budget errors of up to several "
     "percent per step."),
    (8, "pond_values_from_cells_beneath", "output_extraction", {"lake_from": "cells"},
     "Pond stage and pond chloride are taken from the head and concentration of the cells beneath the pond instead "
     "of the LAK stage and the LKT concentration."),
]
TRAPS.append(
    (9, "seepage_load_in_grams", "unit_conversion", {"mass_unit": "g"},
     "The transport budget is in model units (mg/L x m3 = g); the value is reported as it stands although the load "
     "is asked in kg."))
EXTRA = [("info_delivered_steps_and_solver", {"nstp": "delivered", "ims": "delivered"}),
         ("info_solver_closure_1e-3", {"ims": {"outer_dvclose": 1e-3, "inner_dvclose": 1e-3, "rclose": 0.1}}),
         ("info_10_day_steps", {"nstp": 3})]


def one(job):
    name, v = job
    ws = scratch(TID, "t_" + name)
    a = M.solve(v, ws=ws)
    clean_binaries(ws)
    return name, {k: a[k] for k in M.KEYS}


if __name__ == "__main__":
    t0 = time.time()
    ref = json.loads((REF / TID / "answer.json").read_text())
    jobs = [(t[1], t[3]) for t in TRAPS] + EXTRA
    with Pool(2) as p:
        res = dict(p.map(one, jobs, chunksize=1))
    summary = {}
    for n, name, typ, v, desc in TRAPS:
        r = save_trap(TID, n, name, typ, desc, ref, res[name], M.TOL, note=f"variant of model.solve: {json.dumps(v)}")
        summary[f"trap{n}_{name}"] = r["max_shift_over_tol"]
    info = {}
    from common import shifts
    for name, v in EXTRA:
        s = shifts(ref, res[name], M.TOL)
        info[name] = {"variant": v, "answer": res[name], "shift_over_tol": {k: s[k]["ratio"] for k in M.KEYS}}
        print(name, {k: round(s[k]["ratio"], 2) for k in M.KEYS})
    (REF / TID / "traps" / "summary.json").write_text(json.dumps({"max_shift_over_tol": summary, "info_runs": info,
                                                                 "wall_s": time.time() - t0}, indent=1))
    print("wall", round(time.time() - t0))
