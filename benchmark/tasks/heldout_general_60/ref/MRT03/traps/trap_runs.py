"""MRT03 trap runs (each trap made wrong on its own)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, RUNROOT, P
TOL = {"tce_shallow_1to2m_12yr_ug_per_L": 0.05, "tce_deep_7to8m_12yr_ug_per_L": 0.05}
base = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
cases = {
    "trap1_vertical_transverse_in_ATV": dict(use_atv=True),          # ATH2 then defaults to ATH1
    "trap2_koc_mLg_not_converted": dict(koc=94.0),                  # Kd 1000x too large
    "trap2b_rhob_left_in_gcm3": dict(rhob=1.85),                    # Kd*rhob 1000x too small
    "trap3_K_ft_per_d_not_converted": dict(ft_to_m=1.0),
}
sel = sys.argv[1:] or list(cases)
for name in sel:
    ov = cases[name]
    a = run(os.path.join(RUNROOT, "trap_" + name), **ov)
    rel = {k: a[k] / base[k] - 1 for k in TOL}
    rec = {"override": ov, "answer": a, "rel_shift": rel, "shift_over_tol": {k: abs(rel[k]) / TOL[k] for k in TOL}}
    json.dump(rec, open(os.path.join(here, name + ".json"), "w"), indent=1)
    print(name, json.dumps(rec))
