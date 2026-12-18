"""ERT05 trap run: bulk effective diffusion coefficient De entered directly as MF6 DIFFC
(MF6 multiplies DIFFC by porosity, so DIFFC must be De/porosity)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT
TOL = {"conc_0p30m_25yr_mg_per_L": 0.03, "mass_into_clay_25yr_g_per_m2": 0.03}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {"trap1_De_as_diffc": dict(divide_by_porosity=False)}
for name, ov in cases.items():
    a = run(os.path.join(RUNROOT, "trap_" + name), **ov)
    rel = {k: a[k] / base[k] - 1 for k in base}
    rec = {"override": ov, "answer": a, "rel_shift": rel, "shift_over_tol": {k: abs(rel[k]) / TOL[k] for k in base}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
