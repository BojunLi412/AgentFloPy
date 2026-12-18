"""MRT01 trap runs (each trap made wrong on its own)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT
TOL = {"chloride_well_2yr_mg_per_L": 0.05, "chloride_well_15yr_mg_per_L": 0.05}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {"trap1_chd_inflow_not_in_ssm": dict(ssm_chd=False),
         "trap2_river_inflow_not_in_ssm": dict(ssm_riv=False),
         "trap3_initial_conc_default_zero": dict(c_init=0.0)}
sel = sys.argv[1:] or list(cases)
for name in sel:
    ov = cases[name]
    a = run(os.path.join(RUNROOT, "trap_" + name), **ov)
    a.pop("_diag", None)
    rel = {k: a[k] / base[k] - 1 for k in TOL}
    rec = {"override": ov, "answer": a, "rel_shift": rel, "shift_over_tol": {k: abs(rel[k]) / TOL[k] for k in TOL}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
