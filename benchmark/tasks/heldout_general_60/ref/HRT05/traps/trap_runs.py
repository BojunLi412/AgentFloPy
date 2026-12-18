"""HRT05 trap runs (each trap made wrong on its own)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT, P
TOL = {"lake_sulfate_30yr_mg_per_L": 0.04, "time_lake_exceeds_600_mg_per_L_yr": 0.04}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {
    "trap1_runoff_concentration_not_set_in_LKT": dict(runoff_conc_set=False),   # LKT default 0
    "trap2_east_boundary_inflow_conc_missing": dict(east_in_ssm=False),        # east CHD feeds the pit lake
    "trap3_aquifer_initial_sulfate_default_zero": dict(aq_ic=False),
    "trap4_lake_wall_connections_omitted": dict(conn_mode="vertical_only"),
    "trap5_runoff_Ls_not_converted": dict(Ls_to_m3d=1.0),
}
sel = sys.argv[1:] or list(cases)
for name in sel:
    ov = cases[name]
    a = run(os.path.join(RUNROOT, "trap_" + name), **ov)
    diag = a.pop("_diag")
    rel = {k: ((a[k] / base[k] - 1) if a[k] == a[k] else None) for k in TOL}
    rec = {"override": ov, "answer": a, "diag": diag, "rel_shift": rel,
           "shift_over_tol": {k: (abs(rel[k]) / TOL[k] if rel[k] is not None else "threshold not reached in 30 yr") for k in TOL}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
