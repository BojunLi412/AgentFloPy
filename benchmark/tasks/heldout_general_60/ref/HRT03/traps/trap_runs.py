"""HRT03 trap runs: each trap made wrong on its own, then the minimum interception rate re-solved."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import solve, P
TOL = {"min_interception_rate_m3_per_d": 0.05}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {
    "trap1_confined_icelltype_default": dict(icelltype=0),          # NPF default: confined, full-thickness T
    "trap2_koc_L_per_kg_not_converted": dict(koc=83.0),             # Kd 1000x too large
    "trap3_end_of_horizon_instead_of_max": dict(criterion="end"),   # checks only the 30-yr value
    "trap4_mgd_as_million_litres": dict(mgd=1000.0),                # 0.75 MGD read as 750 m3/d
    "info_decay_in_sorbed_phase_too": dict(decay_sorbed=True),
}
sel = sys.argv[1:] or list(cases)
for name in sel:
    ov = cases[name]
    r = solve("trap_" + name, **ov)
    a = {"min_interception_rate_m3_per_d": r["min_interception_rate_m3_per_d"]}
    rel = {k: (a[k] / base[k] - 1) for k in TOL}
    rec = {"override": ov, "answer": a, "history": r["history"], "rel_shift": rel,
           "shift_over_tol": {k: abs(rel[k]) / TOL[k] for k in TOL}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
