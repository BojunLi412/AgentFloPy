"""ERT04 verification: Wilson & Miller (1978) steady-state solution for a continuous point source in 2-D
uniform flow with first-order decay, plus grid refinement, XT3D on/off and a longer run (steady-state check)."""
import json, os
import numpy as np
from scipy.special import k0
from model import run, RUNROOT, P, YR

here = os.path.dirname(os.path.abspath(__file__))
v = P["K"] * (P["hw"] - P["he"]) / ((P["ncol"] - 1) * P["dx"]) / P["por"]
DL, DT = P["al"] * v, P["at"] * v
lam = np.log(2) / (P["thalf_yr"] * YR)
M = P["mdot_kg_yr"] * 1000 / YR
def cw(x, y):
    beta = np.sqrt((v * v / (4 * DL) + lam) * (x * x / DL + y * y / DT))
    return 1000 * M / (2 * np.pi * P["por"] * P["b"] * np.sqrt(DL * DT)) * np.exp(v * x / (2 * DL)) * k0(beta)
an = {"conc_centerline_150m_ug_per_L": cw(150, 0), "conc_offaxis_150m_15m_ug_per_L": cw(150, 15)}
base = json.load(open(os.path.join(here, "answer.json")))
out = {"v_m_per_d": v, "analytic": an, "reference": base}
noxt = run(os.path.join(RUNROOT, "run_xt3doff"), xt3d=False)
longer = run(os.path.join(RUNROOT, "run_30yr"), xt3d=False, tend=30 * YR)
fine = run(os.path.join(RUNROOT, "run_fine"), xt3d=False, nrow=241, ncol=481, dx=1.25, dt=5.0,
           hw=P["he"] + (P["hw"] - P["he"]) * 480 * 1.25 / 600.0, src=(120, 80),
           obs={"conc_centerline_150m_ug_per_L": (120, 200), "conc_offaxis_150m_15m_ug_per_L": (108, 200)})
out.update({"xt3d_off": noxt, "xt3d_off_30yr": longer, "fine_dx1.25_dt5_xt3doff": fine})
for name in ["xt3d_off", "xt3d_off_30yr", "fine_dx1.25_dt5_xt3doff", "analytic"]:
    out["rel_diff_" + name] = {k: out[name][k] / base[k] - 1 for k in base}
json.dump(out, open(os.path.join(here, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
