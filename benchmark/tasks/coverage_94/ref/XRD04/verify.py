"""XRD04 verification: refinement, alternative (equivalent) dual-domain parameterisations, mass balance, proof that
the remedial target is not met, choices left open.  Writes verify.json.   python verify.py [nproc]"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path
import model

HERE = Path(__file__).resolve().parent
KEYS = model.KEYS
CASES = {
    "reference": {},
    "time_steps_24_per_year": dict(steps_per_year=24),
    "grid_5m": dict(refine=2),
    "grid_5m_time_steps_24_per_year": dict(refine=2, steps_per_year=24),
    "alt_volfrac_0.5_converted": dict(f_im=0.5),
    "alt_volfrac_0.9_converted": dict(f_im=0.9),
    "open_adv_upstream": dict(scheme="UPSTREAM"),
    "open_dsp_xt3d_off": dict(xt3d_off=True),
}


def one(item):
    name, kw = item
    return name, model.run(**kw)


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    with Pool(n) as p:
        res = dict(p.map(one, CASES.items(), chunksize=1))
    ref = res["reference"]
    out = {}
    for name in CASES:
        r = res[name]
        out[name] = {"keys": {k: r[k] for k in KEYS},
                     "rel_change": {k: (r[k] - ref[k]) / ref[k] for k in KEYS if r[k] is not None},
                     "c_ew1_min_after_shutdown_ug_L": r["_c_ew1_min_after_shutdown"], "c_ew1_end_ug_L": r["_c_ew1_end"],
                     "first_time_below_target_yr": r["_first_time_below_target_yr"],
                     "balance_residual_kg": r["_balance_residual_kg"], "head_min_m": r["_head_min"],
                     "c_min_anywhere": r["_c_min_anywhere"], "runtime_s": r["_runtime_s"]}
        print(name, {k: (round(r[k], 3) if r[k] is not None else None) for k in KEYS},
              {k: round(v, 4) for k, v in out[name]["rel_change"].items()}, round(r["_c_ew1_min_after_shutdown"], 1),
              round(r["_runtime_s"], 1), flush=True)
    out["mass_balance_reference_kg"] = {k: ref[k] for k in ("_mass_initial_kg", "_well_out_total_kg", "_chd_out_total_kg",
                                                            "_mass_end_kg", "_balance_residual_kg")}
    worst = min(v["c_ew1_end_ug_L"] for v in out.values() if "c_ew1_end_ug_L" in v)
    out["infeasibility"] = {
        "target_ug_L": model.C_TARGET, "lowest_c_ew1_at_year_42_over_all_cases_ug_L": worst,
        "margin_factor": worst / model.C_TARGET,
        "note": "After shutdown the concentration at EW-1 climbs back above the target within a few time steps "
                "(c_ew1_min_after_shutdown_ug_L is the first value after shutdown, still rising), peaks near "
                "1,770 ug/L and is still almost twice the target at year 42 in every case.  So no time exists "
                "from which it stays below the target for the rest of the simulation; the only crossing below "
                "the target is the one during pumping (first_time_below_target_yr)."}
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
    print(out["infeasibility"])
