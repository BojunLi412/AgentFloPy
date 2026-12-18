"""HSB02 trap runs: each run changes exactly one thing relative to the reference (model.py).
Writes one JSON per trap in this folder with the shift of every key relative to its tolerance.
Heavy (8 runs of 10-60 s): run on a compute node, e.g.
  srun ... -c 8 --chdir <this folder> python run_traps.py"""
import json, os, sys, math, shutil
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M

TOL = {"time_to_limit_days": ("rel", 0.025), "subsidence_3yr_ft": ("rel", 0.025), "subsidence_25yr_ft": ("rel", 0.03), "drawdown_25yr_ft": ("rel", 0.03)}
TRAPS = [
    ("1_unit_conversion", "gal/min converted to m3/d (x5.451) and entered as if it were ft3/d (correct: x192.5)", dict(gpm_to_cfd=5.451)),
    ("2_default_values_gammaw_beta", "GAMMAW and BETA left at the SI defaults (9806.65 N/m3, 4.6512e-10 1/Pa) in a model in feet: water compressibility 3.3 times too large",
     dict(gammaw=9806.65, beta=4.6512e-10)),
    ("3_mf6_behavior_thick_times_rnb", "THICK given as the aggregate clay thickness (90 ft / 40 ft) with RNB = n_equiv; CSUB uses THICK x RNB as the system thickness",
     dict(lens_mode="equivalent_total")),
    ("4_mf6_behavior_pcs0_offset", "preconsolidation head entered as the elevation 365 ft in PCS0 without SPECIFIED_INITIAL_PRECONSOLIDATION_STRESS: a positive offset, silently reset to the initial stress",
     dict(pcs0=365.0)),
    ("5_storage_setting_h0_offset", "starting head of the delay beds entered as 380 ft in H0 without SPECIFIED_INITIAL_DELAY_HEAD: H0 is an offset, the beds start 380 ft above the aquifer head",
     dict(h0_delay=380.0)),
    ("6_time_discretization", "one time step per year", dict(nstp_per_year=1)),
    ("7_solver_convergence", "IMS switched to COMPLEXITY COMPLEX after the default (SIMPLE, 25 outer iterations) stops with a convergence failure: the preset "
     "loosens OUTER_DVCLOSE to 0.1 ft; normal termination, but the budget error reaches several percent", dict(ims=dict(complexity="COMPLEX"))),
    ("8_mf6_behavior_smoothing_option", "ELASTIC_INELASTIC_SMOOTHING switched on (the documentation offers it to improve convergence of delay interbeds): the "
     "0.1 % transition window is re-anchored at the preconsolidation stress of every time step, so with small stress increments per step the beds stay "
     "almost elastic", dict(csub_extra=dict(head_based=True, elastic_inelastic_smoothing=True))),
]

def shift(ref, val, tol):
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return float("inf")
    kind, v = tol
    return abs(val - ref) / (v * abs(ref)) if kind == "rel" else abs(val - ref) / v

def one(a):
    name, kw = a
    try:
        r = M.build_and_run(os.path.join(HERE, "run_" + name), **kw)
        return name, {k: r[k] for k in list(M.KEYS) + ["_max_abs_pct_discrepancy", "_nonconverged_steps", "_min_head_by_layer", "_runtime_s"]}
    except AssertionError as e:
        return name, {"error": str(e)[-400:]}

if __name__ == "__main__":
    only = sys.argv[1:]                      # optional: trap numbers to (re)run, e.g. "8"; the reference run is always made
    if only:
        TRAPS = [t for t in TRAPS if t[0].split("_")[0] in only]
    jobs = [("ref", {})] + [(n, kw) for n, _, kw in TRAPS]
    # also record what the IMS defaults do without CONTINUE (must fail loudly) for the solver_convergence trap
    jobs.append(("7b_default_ims", dict(ims={})))
    with Pool(min(8, len(jobs))) as p:
        res = dict(p.map(one, jobs))
    ref = res["ref"]
    for name, desc, kw in TRAPS:
        r = res[name]
        rec = {"trap": name, "description": desc, "changed": {k: (v if not isinstance(v, dict) else v) for k, v in kw.items()}}
        if "error" in r:
            rec["error"] = r["error"]; rec["moves_a_key_beyond_tol"] = False
        else:
            rec["keys"] = {k: {"reference": float(ref[k]), "trap": (None if math.isnan(r[k]) else float(r[k])),
                               "shift_over_tol": (None if math.isinf(shift(ref[k], r[k], TOL[k])) else round(float(shift(ref[k], r[k], TOL[k])), 2))} for k in M.KEYS}
            rec["note"] = "shift_over_tol null = the limit is never reached in the trap run (no value)" if any(v["trap"] is None for v in rec["keys"].values()) else ""
            rec["max_abs_budget_discrepancy_pct"] = r["_max_abs_pct_discrepancy"]
            rec["moves_a_key_beyond_tol"] = bool(any((v["shift_over_tol"] is None) or v["shift_over_tol"] > 1.0 for v in rec["keys"].values()))
        if name.startswith("7_"):
            rec["ims_defaults_without_continue"] = res["7b_default_ims"].get("error", "ran to completion: " + json.dumps({k: res["7b_default_ims"].get(k) for k in M.KEYS}))
        json.dump(rec, open(os.path.join(HERE, f"trap_{name}.json"), "w"), indent=1)
        print(name, {k: v["shift_over_tol"] for k, v in rec.get("keys", {}).items()}, rec["moves_a_key_beyond_tol"], rec.get("error", "")[:100])
    for d in os.listdir(HERE):
        if d.startswith("run_") and os.path.isdir(os.path.join(HERE, d)):
            shutil.rmtree(os.path.join(HERE, d), ignore_errors=True)
