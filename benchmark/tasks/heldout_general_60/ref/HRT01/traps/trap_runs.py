"""HRT01 trap runs (each trap made wrong on its own). Info run: explicit (lagged) coupling."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT, P
TOL = {"dce_well_25yr_ug_per_L": 0.06, "time_tce_well_exceeds_5_ug_per_L_yr": 0.04, "pce_well_25yr_ug_per_L": 0.05}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {
    "trap1_mass_yield_unity": dict(yield_mode="unity"),            # 1 mg parent -> 1 mg daughter
    "trap2_no_production_from_sorbed_parent": dict(prod_sorbed=False),
    "trap3_foc_percent_as_fraction": dict(foc=0.10),              # 0.10 % read as 0.10
    "trap4_no_production_in_source_cells": dict(prod_in_cnc=False),  # e.g. daughter source from MF6 DECAY budget (skips CNC cells)
    "info_lagged_coupling": dict(lagged=True),
}
sel = sys.argv[1:] or list(cases)
for name in sel:
    ov = cases[name]
    a = run(os.path.join(RUNROOT, "trap_" + name), **ov)
    rel = {k: ((a[k] / base[k] - 1) if a[k] == a[k] else None) for k in TOL}
    rec = {"override": ov, "answer": a, "rel_shift": rel,
           "shift_over_tol": {k: (abs(rel[k]) / TOL[k] if rel[k] is not None else "threshold never reached") for k in TOL}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
