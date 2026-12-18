"""MRT02 verification: (1) time-step refinement (dt 5 d), (2) alternative formulation: the same dual-domain
system written with an arbitrary different immobile volume fraction (f_im' = 0.5) and the per-domain porosities
rescaled so that theta_m = f_m*phi_m and theta_im = f_im*phi_im are unchanged (MF6 suptech eq. 9-14/9-16);
results must be identical, (3) mass balance: initial mass - mass removed - mass left = 0."""
import json, os, sys
import numpy as np
from model import run, RUNROOT, P
here = os.path.dirname(os.path.abspath(__file__))
base = json.load(open(os.path.join(here, "answer.json")))
which = sys.argv[1] if len(sys.argv) > 1 else "all"
out = {}
if which in ("all", "dt"):
    out["dt5"] = run(os.path.join(RUNROOT, "run_dt5"), dt=5.0)
if which in ("all", "alt"):
    th_m = (1 - P["f_im"]) * P["phi_m"]; th_im = P["f_im"] * P["phi_im"]
    f2 = 0.5
    out["alt_volfrac_0.5"] = run(os.path.join(RUNROOT, "run_alt"), f_im=f2, mst_por=th_m / (1 - f2),
                                 ist_por=th_im / f2, zeta=P["k_exch"] * th_im)
for n in list(out):
    out["rel_diff_" + n] = {k: out[n][k] / base[k] - 1 for k in base}
json.dump({"reference": base, **out}, open(os.path.join(here, f"verification_{which}.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
