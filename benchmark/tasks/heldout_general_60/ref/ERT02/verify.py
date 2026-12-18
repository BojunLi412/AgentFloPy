"""ERT02 verification: analytic third-type-inlet solution with retardation and first-order decay
(van Genuchten and Alves 1982), plus grid / time-step refinement."""
import json, os
import numpy as np
from scipy.special import erfc
from scipy.optimize import brentq
from model import run, RUNROOT, P, YR

def erfcx_safe(a, b):
    # exp(a) * erfc(b) computed stably
    from scipy.special import erfcx
    return np.exp(a - b * b) * erfcx(b) if b > 0 else np.exp(a) * erfc(b)

def c_third(x, t, v, D, R, mu, c0):
    u = v * np.sqrt(1 + 4 * mu * D / v ** 2)
    s = 2 * np.sqrt(D * R * t)
    A1 = v / (v + u) * erfcx_safe((v - u) * x / (2 * D), (R * x - u * t) / s)
    A2 = v / (v - u) * erfcx_safe((v + u) * x / (2 * D), (R * x + u * t) / s)
    A3 = v * v / (2 * mu * D) * erfcx_safe(v * x / D - mu * t / R, (R * x + v * t) / s)
    return c0 * (A1 + A2 + A3)

here = os.path.dirname(os.path.abspath(__file__))
v = P["q"] / P["por"]; D = P["alpha"] * v
R = 1 + P["rhob"] * P["kd"] / P["por"]
mu = np.log(2) / P["thalf_w"] + P["rhob"] * P["kd"] / P["por"] * np.log(2) / P["thalf_s"]
an = {"conc_well_20yr_ug_per_L": c_third(P["xobs"], 20 * YR, v, D, R, mu, P["c0"]),
      "time_well_10ug_per_L_yr": brentq(lambda t: c_third(P["xobs"], t, v, D, R, mu, P["c0"]) - P["thresh"], 100, 7000) / YR}
base = json.load(open(os.path.join(here, "answer.json")))
fine = run(os.path.join(RUNROOT, "run_fine"), dx=0.25, dt=1.25)
coarse = run(os.path.join(RUNROOT, "run_coarse"), dx=1.0, dt=5.0)
out = {"analytic": an, "reference": base, "refined_dx0.25_dt1.25": fine, "coarser_dx1_dt5": coarse,
       "R": R, "mu_per_d": mu,
       "rel_diff_vs_analytic": {k: base[k] / an[k] - 1 for k in base},
       "rel_diff_refined": {k: fine[k] / base[k] - 1 for k in base},
       "rel_diff_coarse": {k: coarse[k] / base[k] - 1 for k in base}}
json.dump(out, open(os.path.join(here, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
