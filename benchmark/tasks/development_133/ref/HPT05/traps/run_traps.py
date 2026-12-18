"""HPT05 traps: (1) RIV not listed in the GWT SSM sources (river water enters with C=0); (2) GWT run over the
1-day steady flow period (transport never reaches steady state); (3) riverbed K in ft/d not converted when
computing RIV conductance; (4) river leakage left as a distributed cell source (no IFLOWFACE = -1), so
particles placed on the riverbed do not enter through the cell top."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
res = {}
for name, kw in {"riv_missing_from_ssm": dict(ssm=False), "gwt_over_1day_period": dict(gwt_perlen=1.0),
                 "bed_k_ftd_not_converted": dict(ft=1.0), "riv_no_iflowface": dict(iflowface=False)}.items():
    a, info = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "shift": {k: abs(a[k] - ref[k]) for k in a},
                 "rel_shift_time": abs(a["min_travel_time_d"] - ref["min_travel_time_d"]) / ref["min_travel_time_d"]}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(json.dumps(res, indent=1))
