import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, clean
TOL = {"depletion_60d_L_per_s": 0.05, "depletion_365d_L_per_s": 0.05}
ref = clean(json.load(open(os.path.join(os.path.dirname(here), "answer.json"))))
res = {}
for t in ["confined_storage", "rlen_valley", "total_exchange"]:
    a = clean(run(os.path.join(here, t), trap=t))
    res[t] = {k: {"answer": float(a[k]), "shift_rel": float(a[k] / ref[k] - 1), "shift_over_tol": float(abs(a[k] / ref[k] - 1) / TOL[k])} for k in ref}
json.dump(res, open(os.path.join(here, "trap_results.json"), "w"), indent=2)
print(json.dumps(res, indent=1))
