"""MRT04 trap runs (each trap made wrong on its own)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT, P
TOL = {"peak_atrazine_well_ug_per_L": 0.05, "time_well_exceeds_0p1_ug_per_L_yr": 0.05}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {
    # Freundlich constant given for mg/L and mg/kg used unchanged while the model runs in ug/L
    "trap1_freundlich_kf_not_converted": dict(kf_model=P["kf_mg"]),
    # Freundlich constant converted to ug/L, ug/kg (Kf*1000^(1-n)) but bulk density kept in kg/m3
    "trap1b_freundlich_kf_ug_per_kg_with_rhob_kgm3": dict(kf_model=P["kf_mg"] * 1000 ** (1 - P["n"])),
    # Freundlich constant divided by 1000 as if it were a linear Kd (exponent ignored in the conversion)
    "trap1c_freundlich_kf_linear_conversion": dict(kf_model=P["kf_mg"] / 1000.0),
    # particle (grain) density used as bulk density
    "trap2_particle_density_as_bulk_density": dict(rhob=P["rho_s"]),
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
