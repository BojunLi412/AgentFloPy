"""MSB01 trap runs: each run changes exactly one thing relative to the reference (model.py).
Writes one JSON per trap in this folder with the shift of every key relative to its tolerance."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M

TOL = {"subsidence_end_pumping_mm": ("rel", 0.03), "residual_subsidence_mm": ("rel", 0.03), "drawdown_l3_hospital_m": ("rel", 0.03)}
TRAPS = [
    ("1_unit_conversion", "pumping rates entered as L/s x 3.6 (m3 per hour) instead of x 86.4 (m3 per day)", dict(lps_to_m3d=3.6)),
    ("2_mf6_behavior_pcs0_sign", "HEAD_BASED relative PCS0 given as +4 (a positive offset is silently reset to the initial stress = normally consolidated) instead of -4",
     dict(pcs0=+M.PRECON_OFFSET)),
    ("3_storage_setting_iconvert", "STO ICONVERT left at 0 for layer 1 (Sy never used; layer 1 has no storage because SS must be 0 with CSUB)",
     dict(l1_iconvert=0)),
]

def shift(ref, val, tol):
    kind, v = tol
    return abs(val - ref) / (v * abs(ref)) if kind == "rel" else abs(val - ref) / v

if __name__ == "__main__":
    ref = M.build_and_run(os.path.join(HERE, "run_ref"))
    out = {}
    for name, desc, kw in TRAPS:
        r = M.build_and_run(os.path.join(HERE, "run_" + name), **kw)
        rec = {"trap": name, "description": desc, "changed": {k: v for k, v in kw.items()},
               "keys": {k: {"reference": float(ref[k]), "trap": float(r[k]), "shift_over_tol": round(float(shift(ref[k], r[k], TOL[k])), 2)} for k in M.KEYS}}
        rec["moves_a_key_beyond_tol"] = bool(max(v["shift_over_tol"] for v in rec["keys"].values()) > 1.0)
        json.dump(rec, open(os.path.join(HERE, f"trap_{name}.json"), "w"), indent=1)
        out[name] = {k: v["shift_over_tol"] for k, v in rec["keys"].items()}
        print(name, out[name], rec["moves_a_key_beyond_tol"])
    import shutil
    for d in os.listdir(HERE):
        if d.startswith("run_") and os.path.isdir(os.path.join(HERE, d)):
            shutil.rmtree(os.path.join(HERE, d))
