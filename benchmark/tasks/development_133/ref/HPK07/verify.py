"""HPK07 verification: forward check of the fitted K, an independent secant (Newton) fit from a different start,
the K uncertainty implied by the 0.005 ft reading resolution, and a tighter-solver forward run."""
import json, os
import numpy as np
import model
from model import simulate, run, OBS_STAGE, FT
here = os.path.dirname(os.path.abspath(__file__))
ref = json.load(open(os.path.join(here, "answer.json")))
k = ref["lakebed_k_m_per_d"]
s, q = simulate(k, os.path.join(here, "verify_fwd"))
# independent secant iteration in ln K from K = 0.2 m/d
x0, x1 = np.log(0.2), np.log(0.1)
f0 = simulate(np.exp(x0), os.path.join(here, "verify_sec"))[0] - OBS_STAGE
f1 = simulate(np.exp(x1), os.path.join(here, "verify_sec"))[0] - OBS_STAGE
for it in range(30):
    x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
    x0, f0, x1 = x1, f1, x2
    f1 = simulate(np.exp(x1), os.path.join(here, "verify_sec"))[0] - OBS_STAGE
    if abs(f1) < 1e-6:
        break
kres = {}
for d in (+0.005, -0.005):
    kres[d] = run(os.path.join(here, "verify_res"), obs=OBS_STAGE + d * FT)["lakebed_k_m_per_d"]
out = {"fitted_k": k, "forward_stage": s, "obs_stage": OBS_STAGE, "stage_residual_m": s - OBS_STAGE,
       "secant_fit_k": float(np.exp(x1)), "secant_iterations": it + 1,
       "k_if_reading_plus_0.005ft": kres[0.005], "k_if_reading_minus_0.005ft": kres[-0.005]}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
print(out)
