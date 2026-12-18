import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, answer
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
tol = {"recharge_to_water_table_m3": 0.05, "total_et_m3": 0.03}
res = {}
for t in ("thti_residual", "no_gwet"):
    a = answer(run(os.path.join(here, t), trap=t))
    res[t] = {"answer": a, "rel_shift": {k: (a[k] - ref[k]) / ref[k] for k in ref},
              "shift_over_tol": {k: abs(a[k] - ref[k]) / ref[k] / tol[k] for k in ref}}
json.dump(res, open(os.path.join(here, "trap_results.json"), "w"), indent=2)
print(json.dumps(res, indent=1))
