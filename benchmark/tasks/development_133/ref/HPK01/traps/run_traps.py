"""Run each trap variant of the reference into traps/<trap>/ and record shifts relative to tol."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run

TRAPS = ["no_outlet_mover", "lak_no_time_conversion", "sfr_no_time_conversion", "lake_cells_active", "cell_head_reported"]
TOL = {"lake_stage_m": ("abs", 0.01), "gauge_flow_cfs": ("rel", 0.02), "wellbore_head_m": ("abs", 0.05)}

ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
res = {"reference": ref, "tol": TOL}
for t in TRAPS:
    a = run(os.path.join(here, t), trap=t)
    a = {k: v for k, v in a.items() if not k.startswith("_")}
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
