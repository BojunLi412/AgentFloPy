"""XSB04 trap runs at the design rate: each run changes exactly one thing relative to the reference (model.py).
Writes one JSON per trap in this folder with the shift of the three design-rate keys relative to their tolerance
(the fourth key, the largest admissible rate, follows the subsidence response and is not searched again for each trap).
Run on a compute node:  srun ... -c 10 python run_traps.py"""
import json, os, shutil, sys
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M

TOL = {"subsidence_design_mm": 0.03, "years_to_limit_design": 0.03, "drawdown_town_design_m": 0.03}     # all relative
TRAPS = [
    ("1_existing_model_setting_iconvert", "the storage file of the handed-over model has ICONVERT 0 in every layer; kept, so the specific yield of layer 1 is never used",
     dict(l1_iconvert=0)),
    ("2_solver_convergence_given_ims", "the IMS file of the handed-over model (OUTER_DVCLOSE = INNER_DVCLOSE = 0.05 m, RCLOSE 100 m3/d) kept for the transient run with delay interbeds",
     dict(ims="given")),
    ("3_unit_conversion", "wellfield rate in ML/d entered as m3/d (1 ML = 1000 m3)", dict(ml_to_m3=1.0)),
    ("4_mf6_behavior_wel_period_block", "new wells written as a PERIOD 2 block of the existing WEL file: a new PERIOD block replaces the whole list, the six existing wells stop",
     dict(wel_mode="same_package")),
    ("5_mf6_behavior_thick_per_bed", "aggregate clay thickness of clay_beds.csv entered as THICK with RNB = n_beds (THICK is the thickness of one bed)",
     dict(thick_mode="total")),
    ("6_storage_setting_no_steady_start", "all periods transient from the starting heads of the handed-over model (60 m everywhere, the starting guess of the steady run)",
     dict(steady_first=False)),
    ("7_default_values_formulation", "HEAD_BASED not set: CSUB then uses its default effective-stress formulation (storage decreasing with stress, geostatic stress following the water table)",
     dict(head_based=False)),
    ("8_time_discretization", "one time step per year", dict(nstp=1)),
    ("9_mf6_behavior_smoothing_option", "ELASTIC_INELASTIC_SMOOTHING switched on as a convergence aid", dict(csub_extra=dict(elastic_inelastic_smoothing=True))),
]

def one(a):
    name, kw = a
    try:
        r = M.run_case(os.path.join(HERE, "run_" + name), **kw)
        return name, {"subsidence_design_mm": r["max_subsidence_mm"], "years_to_limit_design": r["years_to_limit"], "drawdown_town_design_m": r["drawdown_town_m"],
                      "budget": r["max_abs_pct_discrepancy"]}
    except AssertionError as e:
        return name, {"error": str(e)[-400:]}

if __name__ == "__main__":
    jobs = [("ref", {})] + [(n, kw) for n, _, kw in TRAPS]
    with Pool(min(10, len(jobs))) as p:
        res = dict(p.map(one, jobs, chunksize=1))
    ref = res["ref"]
    for name, desc, kw in TRAPS:
        r = res[name]
        rec = {"trap": name, "description": desc, "changed": kw}
        if "error" in r:
            rec["error"] = r["error"]; rec["moves_a_key_beyond_tol"] = False
        else:
            rec["keys"] = {}
            for k, tol in TOL.items():
                sh = None if r[k] is None else round(abs(r[k] - ref[k]) / (tol * abs(ref[k])), 2)
                rec["keys"][k] = {"reference": ref[k], "trap": r[k], "shift_over_tol": sh}
            rec["note"] = "shift_over_tol null = the limit is never reached within 30 years in the trap run" if any(v["trap"] is None for v in rec["keys"].values()) else ""
            rec["max_abs_budget_discrepancy_pct"] = r["budget"]
            rec["moves_a_key_beyond_tol"] = bool(any(v["shift_over_tol"] is None or v["shift_over_tol"] > 1.0 for v in rec["keys"].values()))
        json.dump(rec, open(os.path.join(HERE, f"trap_{name}.json"), "w"), indent=1)
        print(name, {k: v["shift_over_tol"] for k, v in rec.get("keys", {}).items()}, rec["moves_a_key_beyond_tol"], rec.get("error", "")[:150])
    for d in os.listdir(HERE):
        if d.startswith("run_") and os.path.isdir(os.path.join(HERE, d)):
            shutil.rmtree(os.path.join(HERE, d), ignore_errors=True)
