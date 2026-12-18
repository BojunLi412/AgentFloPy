import json, os, sys, math
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
tol = {"time_recharge_exceeds_10mgL_yr": 0.04, "nitrate_load_to_water_table_kg_per_ha": 0.05}
res = {}
for t in ("no_infiltration_conc", "uzet_default", "uzf_top_layer_only"):
    a, _ = run(os.path.join(here, t), trap=t)
    a = {k: v for k, v in a.items() if not k.startswith("_")}
    rs = {k: ((a[k] - ref[k]) / ref[k] if math.isfinite(a[k]) else None) for k in ref}
    res[t] = {"answer": a, "rel_shift": rs,
              "shift_over_tol": {k: (abs(rs[k]) / tol[k] if rs[k] is not None else "never exceeds (inf)") for k in ref}}
json.dump(res, open(os.path.join(here, "trap_results.json"), "w"), indent=2)
print(json.dumps(res, indent=1))
