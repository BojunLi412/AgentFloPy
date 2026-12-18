"""XSB06 trap runs: each run changes exactly one thing relative to the reference (model.py).
Writes one JSON per trap in this folder with the shift of every key relative to its tolerance.
Run on a compute node:  srun ... -c 8 python run_traps.py"""
import json, os, shutil, sys
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M

TOL = {"compaction_l2_2025_mm": 0.025, "compaction_l3_2025_mm": 0.03, "days_to_100mm": 0.03, "residual_subsidence_2080_mm": 0.025}   # relative
TRAPS = [
    ("1_mf6_behavior_specified_delay_head_ignored", "starting head of the clay beds given as an absolute head (the earlier steady state) with SPECIFIED_INITIAL_DELAY_HEAD: "
     "MF6 ignores H0 under this option and starts the beds at the cell head, so the stored excess pore pressure is lost", dict(bed_start="absolute_h0")),
    ("2_mf6_behavior_pcs0_sign_effective_stress", "overconsolidation of the layer-2 clay entered as PCS0 = -2.04 (the head-based habit): in the effective-stress "
     "formulation an overconsolidated bed needs a positive offset; the negative one is silently reset (normally consolidated)", dict(l2_pcs_sign=-1.0)),
    ("3_storage_setting_bed_preconsolidation", "PCS0 = 0 for the clay beds: the preconsolidation stress is then the cell stress, which is higher than the stress inside the beds "
     "by their excess pore pressure, so draining the excess is treated as elastic", dict(bed_pcs="cell_stress")),
    ("4_unit_conversion", "pumping rates in m3/h entered as m3/d (not multiplied by 24)", dict(m3h_to_m3d=1.0)),
    ("5_default_values_sgm_sgs", "SGM and SGS left at the CSUB defaults 1.7 and 2.0 instead of 16.5/9.81 and 18.6/9.81", dict(sg="default")),
    ("6_time_discretization", "one time step per year", dict(nstp=1)),
    ("7_mf6_behavior_smoothing_option", "ELASTIC_INELASTIC_SMOOTHING switched on as a convergence aid", dict(csub_extra=dict(elastic_inelastic_smoothing=True))),
]

def one(a):
    name, kw = a
    try:
        r = M.build_and_run(os.path.join(HERE, "run_" + name), **kw)
        d = M.to_answer(r); d["min_after_shutdown"] = r["min_subsidence_after_shutdown_mm"]; d["budget"] = r["max_abs_pct_discrepancy"]
        return name, d
    except AssertionError as e:
        return name, {"error": str(e)[-400:]}

if __name__ == "__main__":
    jobs = [("ref", {})] + [(n, kw) for n, _, kw in TRAPS]
    with Pool(int(os.environ.get("XSB_POOL", "8"))) as p:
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
            nk = "days_after_shutdown_back_to_50mm"
            rec["keys"][nk] = {"reference": ref[nk], "trap": r[nk], "wrong": bool(r[nk] is not None)}
            rec["minimum_subsidence_after_shutdown_mm"] = {"reference": ref["min_after_shutdown"], "trap": r["min_after_shutdown"]}
            rec["note"] = "shift_over_tol null = 100 mm is never reached in the trap run; 'wrong' = the trap run returns a number for the key whose correct answer is null"
            rec["moves_a_key_beyond_tol"] = bool(any((v.get("shift_over_tol") is None and "wrong" not in v) or (v.get("shift_over_tol") or 0) > 1.0 or v.get("wrong") for v in rec["keys"].values()))
        json.dump(rec, open(os.path.join(HERE, f"trap_{name}.json"), "w"), indent=1)
        print(name, {k: v.get("shift_over_tol", v.get("trap")) for k, v in rec.get("keys", {}).items()}, rec["moves_a_key_beyond_tol"], rec.get("error", "")[:150])
    for d in os.listdir(HERE):
        if d.startswith("run_") and os.path.isdir(os.path.join(HERE, d)):
            shutil.rmtree(os.path.join(HERE, d), ignore_errors=True)
