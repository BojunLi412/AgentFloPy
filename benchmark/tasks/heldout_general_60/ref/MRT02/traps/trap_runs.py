"""MRT02 trap runs (each trap made wrong on its own)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT, P
TOL = {"perchlorate_extracted_1yr_ug_per_L": 0.05, "perchlorate_extracted_8yr_ug_per_L": 0.05, "mass_removed_8yr_kg": 0.05}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
fm, fim = 1 - P["f_im"], P["f_im"]
cases = {
    # porosities given per aquifer volume (pre-6.4.2 convention) while VOLFRAC is also set
    "trap1_porosity_per_aquifer_volume": dict(mst_por=fm * P["phi_m"], ist_por=fim * P["phi_im"]),
    # immobile domain left at the IST default CIM = 0
    "trap2_cim_default_zero": dict(cim_equilibrium=False),
    # exchange rate k (per immobile pore volume) entered directly as ZETAIM (per aquifer volume)
    "trap3_zeta_not_scaled": dict(zeta=P["k_exch"]),
}
sel = sys.argv[1:] or list(cases)
for name in sel:
    ov = cases[name]
    a = run(os.path.join(RUNROOT, "trap_" + name), **ov)
    rel = {k: a[k] / base[k] - 1 for k in TOL}
    rec = {"override": ov, "answer": a, "rel_shift": rel, "shift_over_tol": {k: abs(rel[k]) / TOL[k] for k in TOL}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
