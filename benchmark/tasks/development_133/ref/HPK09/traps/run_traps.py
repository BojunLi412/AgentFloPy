import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, clean
TOL = {"gauge_flow_m3_per_s": 0.03, "gauge_nitrate_mgN_per_L": 0.05, "ditch_load_kgN_per_d": 0.05}
ref = clean(json.load(open(os.path.join(os.path.dirname(here), "answer.json"))))
TRAPS = sys.argv[1:] or ["no_time_conversion", "no3_not_converted", "rch_missing_ssm", "sft_upstream_conc_missing"]
res = {}
p = os.path.join(here, "trap_results.json")
if os.path.exists(p):
    res = json.load(open(p))
for t in TRAPS:
    a = clean(run(os.path.join(here, t), trap=t))
    res[t] = {k: {"answer": float(a[k]), "shift_rel": float(a[k] / ref[k] - 1),
                  "shift_over_tol": float(abs(a[k] / ref[k] - 1) / TOL[k])} for k in ref}
    print(t, {k: (round(x["answer"], 4), round(x["shift_over_tol"], 1)) for k, x in res[t].items()}, flush=True)
json.dump(res, open(p, "w"), indent=2)
