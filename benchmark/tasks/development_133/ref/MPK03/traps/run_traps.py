import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, clean
TOL = {"canal_diversion_m3_per_s": 0.03, "canal_seepage_m3_per_d": 0.05, "river_gauge_m3_per_s": 0.03}
ref = clean(json.load(open(os.path.join(os.path.dirname(here), "answer.json"))))
res = {}
for t in ["upto_fixed", "no_time_conversion", "canal_len_cell"]:
    a = clean(run(os.path.join(here, t), trap=t))
    res[t] = {k: {"answer": float(a[k]), "shift_rel": float(a[k] / ref[k] - 1),
                  "shift_over_tol": float(abs(a[k] / ref[k] - 1) / TOL[k])} for k in ref}
json.dump(res, open(os.path.join(here, "trap_results.json"), "w"), indent=2)
for t, v in res.items():
    print(t, {k: (round(x["answer"], 4), round(x["shift_over_tol"], 1)) for k, x in v.items()})
