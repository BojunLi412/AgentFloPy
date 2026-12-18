"""ERT01 trap run: Dirichlet (constant-concentration) inlet cell instead of the flux-type inlet.
Info runs (not traps): advection scheme sensitivity."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT
TOL = {"conc_port_30min_mg_per_L": 0.03, "time_port_75mg_per_L_min": 0.03}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {"trap1_dirichlet_inlet": dict(inlet="cnc"),
         "info_upstream_scheme": dict(scheme="UPSTREAM"), "info_central_scheme": dict(scheme="CENTRAL")}
for name, ov in cases.items():
    a = run(os.path.join(RUNROOT, "trap_" + name), **ov)
    rel = {k: a[k] / base[k] - 1 for k in base}
    rec = {"override": ov, "answer": a, "rel_shift": rel, "shift_over_tol": {k: abs(rel[k]) / TOL[k] for k in base}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
