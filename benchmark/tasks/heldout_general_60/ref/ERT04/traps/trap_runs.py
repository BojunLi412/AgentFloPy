"""ERT04 trap run: mass loading converted to kg/d but concentrations treated as g/m3 (mg/L) -> 1000x too small.
Second variant: kg/yr used as a per-day rate."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT
TOL = {"conc_centerline_150m_ug_per_L": 0.03, "conc_offaxis_150m_15m_ug_per_L": 0.03}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {"trap1_mass_rate_kg_not_g": dict(mass_factor=1.0), "trap1b_per_year_as_per_day": dict(mass_factor=1000.0 * 365.25)}
for name, ov in cases.items():
    a = run(os.path.join(RUNROOT, "trap_" + name), **ov)
    rel = {k: a[k] / base[k] - 1 for k in base}
    rec = {"override": ov, "answer": a, "rel_shift": rel, "shift_over_tol": {k: abs(rel[k]) / TOL[k] for k in base}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
