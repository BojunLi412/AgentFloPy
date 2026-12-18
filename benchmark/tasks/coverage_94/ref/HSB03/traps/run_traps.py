"""HSB03 trap runs: each run changes exactly one thing relative to the reference (model.py).
Writes one JSON per trap in this folder with the shift of every key relative to its tolerance."""
import json, math, os, shutil, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M

TOL = {"compaction_total_mm": ("rel", 0.025), "compaction_aquitard_mm": ("rel", 0.025), "compaction_after_2008_low_mm": ("rel", 0.08),
       "days_to_150mm": ("abs", 60.0)}
TRAPS = [
    ("1_mf6_behavior_chd_cells_do_not_compact", "aquifer heads prescribed with CHD: MF6 computes no compaction (coarse or interbed) in constant-head cells",
     dict(driver="chd")),
    ("2_time_discretization_ts_average", "one time step per measurement interval with a LINEAR time series: the applied head is the time-step average, the seasonal lows are never reached",
     dict(steps=1)),
    ("3_unit_conversion_kv", "clay Kv of 2e-10 m/s entered as 2e-10 m/d (not multiplied by 86400)", dict(kv_clay=M.KV_CLAY_MS)),
    ("4_storage_setting_initial_state", "transient run started from a uniform head (the first upper-aquifer level) instead of the equilibrium profile: the "
     "preconsolidation state is anchored at heads that are too high in the lower part of the aquitard and in the lower aquifer",
     dict(steady_start=False, strt_uniform=6.76)),
]

def shift(ref, val, tol):
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return None
    kind, v = tol
    return round(float(abs(val - ref) / (v * abs(ref)) if kind == "rel" else abs(val - ref) / v), 2)

if __name__ == "__main__":
    ref = M.build_and_run(os.path.join(HERE, "run_ref"))
    for name, desc, kw in TRAPS:
        r = M.build_and_run(os.path.join(HERE, "run_" + name), **kw)
        rec = {"trap": name, "description": desc, "changed": kw,
               "keys": {k: {"reference": float(ref[k]), "trap": (None if math.isnan(r[k]) else float(r[k])), "shift_over_tol": shift(ref[k], r[k], TOL[k])} for k in M.KEYS}}
        rec["note"] = "shift_over_tol null = the 150 mm level is never reached in the trap run" if any(v["trap"] is None for v in rec["keys"].values()) else ""
        rec["moves_a_key_beyond_tol"] = bool(any(v["shift_over_tol"] is None or v["shift_over_tol"] > 1.0 for v in rec["keys"].values()))
        json.dump(rec, open(os.path.join(HERE, f"trap_{name}.json"), "w"), indent=1)
        print(name, {k: v["shift_over_tol"] for k, v in rec["keys"].items()}, rec["moves_a_key_beyond_tol"])
    for d in os.listdir(HERE):
        if d.startswith("run_") and os.path.isdir(os.path.join(HERE, d)):
            shutil.rmtree(os.path.join(HERE, d), ignore_errors=True)
