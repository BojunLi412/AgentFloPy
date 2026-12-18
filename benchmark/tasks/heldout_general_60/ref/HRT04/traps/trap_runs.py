"""HRT04 trap runs (each trap made wrong on its own)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT, P
TOL = {"influent_tce_3yr_ug_per_L": 0.05, "time_influent_below_100_ug_per_L_yr": 0.05, "tce_mass_in_clay_10yr_kg": 0.06}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {
    "trap1_bulk_porosities_entered_as_domain_porosities": dict(por_mode="bulk"),
    "trap2_cim_default_zero": dict(cim_init=False),
    "trap3_domain_bulk_density_scaled_by_volfrac": dict(rhob_mode="scaled"),
    "trap4_unweighted_influent": dict(extraction="unweighted"),
    "trap5_clay_mass_without_sorbed": dict(mass_mode="dissolved"),
}
sel = sys.argv[1:] or list(cases)
for name in sel:
    ov = cases[name]
    a = run(os.path.join(RUNROOT, "trap_" + name), **ov)
    a = {k: v for k, v in a.items() if not k.startswith("_")}
    rel = {k: ((a[k] / base[k] - 1) if a[k] == a[k] else None) for k in TOL}
    rec = {"override": ov, "answer": a, "rel_shift": rel,
           "shift_over_tol": {k: (abs(rel[k]) / TOL[k] if rel[k] is not None else "threshold not reached in 15 yr") for k in TOL}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
