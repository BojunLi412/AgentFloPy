"""HFW02 verification: the fit recovers the synthetic truth (K 14 m/d, R 280 mm/yr) from the rounded data;
refit with unrounded data and with unweighted (raw-unit) residuals to show the answer is weighting-robust;
local identifiability (Jacobian singular values)."""
import json
import numpy as np
from scipy.optimize import least_squares
import model

out = {"truth": {"K_sand_m_per_d": model.K_TRUE, "recharge_mm_per_yr": model.R_TRUE},
       "reference_fit": {k: v for k, v in model.fit("reference").items() if k in ("K_sand_m_per_d", "recharge_mm_per_yr", "cost")}}
s = model.simulate(model.K_TRUE, model.R_TRUE, tag="truth")
exact = dict(s["heads"]); exact["gain_L_per_s"] = s["gain_L_per_s"]
f = model.fit("reference", obs=exact)
out["fit_unrounded_data"] = {k: f[k] for k in ("K_sand_m_per_d", "recharge_mm_per_yr")}
obs = model.observations()
names = list(model.OBS)
def resid(p):
    K, R = np.exp(p)
    s = model.simulate(K, R, tag="fit_raw")
    return np.array([s["heads"][n] - obs[n] for n in names] + [s["gain_L_per_s"] - obs["gain_L_per_s"]])
sol = least_squares(resid, x0=np.log([8.0, 200.0]), diff_step=1e-3, xtol=1e-12, ftol=1e-12)
out["fit_raw_units"] = {"K_sand_m_per_d": float(np.exp(sol.x[0])), "recharge_mm_per_yr": float(np.exp(sol.x[1]))}
out["jacobian_singular_values_raw"] = np.linalg.svd(sol.jac, compute_uv=False).tolist()
print(json.dumps(out, indent=1))
(model.HERE / "verify.json").write_text(json.dumps(out, indent=1))
