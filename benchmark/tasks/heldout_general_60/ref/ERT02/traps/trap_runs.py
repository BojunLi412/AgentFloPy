"""ERT02 trap runs: inconsistent mass units in bulk density x Kd (two variants of the same trap)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT
TOL = {"conc_well_20yr_ug_per_L": 0.03, "time_well_10ug_per_L_yr": 0.03}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {"trap1_rhob_gcm3_with_kd_m3kg": dict(rhob=1.75, kd=0.6e-3),
         "trap1b_rhob_kgm3_with_kd_Lkg": dict(rhob=1750.0, kd=0.6)}
for name, ov in cases.items():
    a = run(os.path.join(RUNROOT, "trap_" + name), **ov)
    rel = {k: (a[k] / base[k] - 1) if a[k] == a[k] else None for k in base}
    rec = {"override": ov, "answer": a, "rel_shift": rel,
           "shift_over_tol": {k: (abs(rel[k]) / TOL[k] if rel[k] is not None else "threshold never reached") for k in base}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
