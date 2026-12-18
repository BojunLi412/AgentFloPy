"""Run each trap variant of the reference into traps/<trap>/ and record shifts relative to tol."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run

TRAPS = ["deep_basin_cells_active", "isotropic", "report_leakance", "pan_coefficient_ignored"]
TOL = {"lakebed_k_m_per_d": ("rel", 0.05), "lake_seepage_loss_m3_per_d": ("rel", 0.02)}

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
    r["normal_termination"] = "Normal termination" in open(os.path.join(here, t, "fwd", "mfsim.lst")).read()
    r["outside_tol"] = any(abs(v["shift_over_tol"]) > 1 for v in r.values() if isinstance(v, dict))
    res[t] = r
    print(t, r)
json.dump(res, open(os.path.join(here, "trap_results.json"), "w"), indent=2)
