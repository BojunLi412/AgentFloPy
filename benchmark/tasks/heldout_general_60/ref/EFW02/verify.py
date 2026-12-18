"""EFW02 verification: Theis closed form (scipy exp1) and refinement (half spacing, double steps)."""
import json
import numpy as np
from scipy.special import exp1
import model

T = model.KH * model.B
out = {"reference": model.run("reference", 1), "refined_f2": model.run("reference", 2)}
out["theis"] = {"drawdown_obs_6h_m": float(model.Q / (4 * np.pi * T) * exp1(model.R_OBS ** 2 * model.S / (4 * T * model.T1))),
                "drawdown_obs_36h_m": float(model.Q / (4 * np.pi * T) * exp1(model.R_OBS ** 2 * model.S / (4 * T * model.T2)))}
print(json.dumps(out, indent=1))
(model.HERE / "verify.json").write_text(json.dumps(out, indent=1))
