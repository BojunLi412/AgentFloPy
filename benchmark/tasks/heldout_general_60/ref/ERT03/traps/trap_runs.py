"""ERT03 trap run: Langmuir constant and sorption capacity swapped between DISTCOEF and SP2.
Info run: bulk density left in g/cm3 (unit error, not the listed trap)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT
TOL = {"time_breakthrough_25mg_per_L_h": 0.03, "time_after_switch_5mg_per_L_h": 0.03}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {"trap1_langmuir_params_swapped": dict(swap=True), "info_rhob_in_g_per_cm3": dict(rhob=1.70)}
for name, ov in cases.items():
    a = run(os.path.join(RUNROOT, "trap_" + name), **ov)
    rel = {k: (a[k] / base[k] - 1) if a[k] == a[k] else None for k in base}
    rec = {"override": ov, "answer": a, "rel_shift": rel,
           "shift_over_tol": {k: (abs(rel[k]) / TOL[k] if rel[k] is not None else "threshold not reached") for k in base}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
