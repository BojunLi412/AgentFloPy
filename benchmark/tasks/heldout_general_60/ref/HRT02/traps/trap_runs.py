"""HRT02 trap runs (each trap made wrong on its own)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT, P
TOL = {"no3N_pumped_15yr_mg_per_L": 0.05, "time_pumped_exceeds_6_mgN_per_L_yr": 0.04}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {
    "trap1_nitrate_as_NO3_used_as_N": dict(no3_to_N=1.0),
    "trap2_unweighted_mean_of_screened_cells": dict(extraction="unweighted"),
    "trap3_river_infiltration_not_in_ssm": dict(riv_in_ssm=False),
    "trap4_zero_order_rate_per_aquifer_volume_entered_directly": dict(denit_per_water=False),
    "trap5_initial_nitrate_default_zero": dict(c_init_N=0.0),
    "trap6_layer1_confined_default_icelltype": dict(icelltype1=0),   # NPF default ICELLTYPE=0
}
sel = sys.argv[1:] or list(cases)
for name in sel:
    ov = cases[name]
    a = run(os.path.join(RUNROOT, "trap_" + name), **ov)
    a = {k: v for k, v in a.items() if not k.startswith("_")}
    rel = {k: ((a[k] / base[k] - 1) if a[k] == a[k] else None) for k in TOL}
    rec = {"override": ov, "answer": a, "rel_shift": rel,
           "shift_over_tol": {k: (abs(rel[k]) / TOL[k] if rel[k] is not None else "threshold not reached in 30 yr") for k in TOL}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
