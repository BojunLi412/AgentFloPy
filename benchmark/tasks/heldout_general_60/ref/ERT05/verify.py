"""ERT05 verification: analytic solution of R dC/dt = Dp d2C/dz2 - R*mu*C, C(0,t)=C0, C(z,0)=0
(diffusion with first-order decay; equal decay in both phases so the decay rate in retarded form is lambda).
Mass entered per unit area = integral of J(0,t) = theta*R*C0*sqrt(D')*(sqrt(mu)*erf(sqrt(mu t)) + exp(-mu t)/sqrt(pi t)).
Also refinement (dz/2, dt/2) and the alternative boundary placement (separate aquifer cell above the clay)."""
import json, os
import numpy as np
from scipy.special import erfc, erf
from scipy.integrate import quad
from model import run, RUNROOT, P, YR

here = os.path.dirname(os.path.abspath(__file__))
th, R = P["por"], 1 + P["rhob"] * P["kd"] / P["por"]
Dp = P["De_m2s"] * 86400 / th; Dr = Dp / R; mu = np.log(2) / (P["thalf_yr"] * YR); T = P["tend"]; c0 = P["c0"]
def C(z, t):
    a = z / (2 * np.sqrt(Dr * t)); s = np.sqrt(mu * t)
    return c0 / 2 * (np.exp(-z * np.sqrt(mu / Dr)) * erfc(a - s) + np.exp(z * np.sqrt(mu / Dr)) * erfc(a + s))
J = lambda t: th * R * c0 * np.sqrt(Dr) * (np.sqrt(mu) * erf(np.sqrt(mu * t)) + np.exp(-mu * t) / np.sqrt(np.pi * t))
M = quad(J, 0, T, limit=200)[0]
an = {"conc_0p30m_25yr_mg_per_L": C(P["zobs"], T), "mass_into_clay_25yr_g_per_m2": M}
an_shift = {"conc_0p30m_25yr_mg_per_L (boundary at dz/2)": C(P["zobs"] - P["dz"] / 2, T)}
base = json.load(open(os.path.join(here, "answer.json")))
fine = run(os.path.join(RUNROOT, "run_fine"), dz=0.0025, dt=2.5)
out = {"R": R, "Dp_m2_per_d": Dp, "analytic": an, "analytic_boundary_shift": an_shift, "reference": base,
       "refined_dz0.0025_dt2.5": fine,
       "rel_diff_vs_analytic": {k: base[k] / an[k] - 1 for k in base},
       "rel_diff_refined": {k: fine[k] / base[k] - 1 for k in base}}
json.dump(out, open(os.path.join(here, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
