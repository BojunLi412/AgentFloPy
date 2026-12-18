"""HRT04 verification: (1) time-step refinement (5 d); (2) alternative formulation -- the same physical system
with a different immobile volume fraction (0.40 instead of 0.55) and per-domain porosities and bulk densities
rescaled so that theta_m, theta_im, f_m*rho_b,m and f_im*rho_b,im are unchanged (MF6 suptech eqs 9-14..9-17);
(3) mass balance of the clay-mass key: initial mass - mass extracted by the two wells - mass left (mobile+immobile)
must close (no decay, clean boundary inflow)."""
import json, os, sys
import numpy as np
import flopy
from model import run, RUNROOT, P, YR
here = os.path.dirname(os.path.abspath(__file__))
base = json.load(open(os.path.join(here, "answer.json")))
keys = [k for k in base if not k.startswith("_")]
which = sys.argv[1] if len(sys.argv) > 1 else "all"
out = {}
if which in ("all", "dt"):
    out["dt5"] = run(os.path.join(RUNROOT, "run_dt5"), dt=5.0)
if which in ("all", "alt"):
    f2 = 0.40
    out["alt_volfrac_0.40"] = run(os.path.join(RUNROOT, "run_alt"), f_im=f2,
                                  rhob_m=P["rhob_m"] * (1 - P["f_im"]) / (1 - f2), rhob_im=P["rhob_im"] * P["f_im"] / f2)
for n in list(out):
    out["rel_diff_" + n] = {k: out[n][k] / base[k] - 1 for k in keys}
    out[n] = {k: v for k, v in out[n].items() if not k.startswith("_")}
json.dump({"reference": {k: base[k] for k in keys}, **out}, open(os.path.join(here, f"verification_{which}.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
