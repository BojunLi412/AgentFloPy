"""Run each trap variant of the reference into traps/<trap>/ and record shifts relative to tol."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run

TRAPS = ["lake_cells_active", "bedleak_is_K", "isotropic"]
TOL = {"lake_stage_m": ("abs", 0.02), "gw_inflow_to_lake_m3_per_d": ("rel", 0.02)}

ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
res = {"reference": ref, "tol": TOL}
for t in TRAPS:
    a = run(os.path.join(here, t), trap=t)
    r = {}
    for k, (kind, tol) in TOL.items():
        d = a[k] - ref[k]
        sh = d if kind == "abs" else d / ref[k]
        r[k] = {"value": a[k], "shift": sh, "shift_over_tol": sh / tol}
    r["normal_termination"] = "Normal termination" in open(os.path.join(here, t, "mfsim.lst")).read()
    r["outside_tol"] = any(abs(v["shift_over_tol"]) > 1 for v in r.values() if isinstance(v, dict))
    res[t] = r
    print(t, r)
json.dump(res, open(os.path.join(here, "trap_results.json"), "w"), indent=2)
