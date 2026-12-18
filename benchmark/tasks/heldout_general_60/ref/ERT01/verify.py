"""ERT01 verification: (1) analytic third-type (Lindstrom et al. 1967) semi-infinite solution,
(2) grid/time-step refinement, (3) first-type analytic for comparison."""
import json, os
import numpy as np
from scipy.special import erfc
from scipy.optimize import brentq
from model import run, RUNROOT, P

def third(x, t, v, D):
    a = 2 * np.sqrt(D * t)
    return (0.5 * erfc((x - v * t) / a) + np.sqrt(v * v * t / (np.pi * D)) * np.exp(-(x - v * t) ** 2 / (4 * D * t))
            - 0.5 * (1 + v * x / D + v * v * t / D) * np.exp(v * x / D) * erfc((x + v * t) / a))

here = os.path.dirname(os.path.abspath(__file__))
A = np.pi * (P["diam"] / 2) ** 2; v = P["Q"] / A / P["por"]; D = P["alpha"] * v
c_an = P["c0"] * third(P["xport"], P["t_obs"], v, D)
t_an = brentq(lambda t: P["c0"] * third(P["xport"], t, v, D) - P["thresh"], 1, 200)
base = json.load(open(os.path.join(here, "answer.json")))
fine = run(os.path.join(RUNROOT, "run_fine"), dx=0.125, dt=0.0625, xport=8.25)
out = {"analytic": {"conc_port_30min_mg_per_L": c_an, "time_port_75mg_per_L_min": t_an},
       "reference": base, "refined_dx0.125_dt0.0625": fine}
for k in base:
    out.setdefault("rel_diff_vs_analytic", {})[k] = base[k] / out["analytic"][k] - 1
    out.setdefault("rel_diff_refined", {})[k] = fine[k] / base[k] - 1
json.dump(out, open(os.path.join(here, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
