"""MRT05 trap runs (each trap made wrong on its own)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT, P
TOL = {"tds_drain_outflow_25yr_mg_per_L": 0.04, "tds_obs_well_25yr_mg_per_L": 0.04}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {"trap1_et_removes_salt_default_ssm": dict(et_in_ssm=False),
         "trap2_unweighted_drain_average": dict(),
         "trap3_canal_seepage_not_in_ssm": dict(canal_in_ssm=False)}
sel = sys.argv[1:] or list(cases)
for name in sel:
    ov = cases[name]
    a = run(os.path.join(RUNROOT, "trap_" + name), **ov)
    if name.startswith("trap2"):   # same model; drain TDS reported as the plain mean of drain-cell concentrations
        a["tds_drain_outflow_25yr_mg_per_L"] = a["_unweighted_drain_mean"]
    a = {k: v for k, v in a.items() if not k.startswith("_")}
    rel = {k: a[k] / base[k] - 1 for k in TOL}
    rec = {"override": ov or "output extraction: unweighted mean of drain-cell concentrations", "answer": a,
           "rel_shift": rel, "shift_over_tol": {k: abs(rel[k]) / TOL[k] for k in TOL}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
