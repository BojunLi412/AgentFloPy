"""MFL07 verification: time-step / cell-size refinement and the Ferris (1951) analytical solution in the
homogeneous limit (beach zone removed)."""
import json, os
import numpy as np
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {}
for dx, dt in ((5.0, 5.0), (5.0, 2.0), (2.5, 2.0), (2.5, 0.5)):
    r = model.run(os.path.join(here, "ws_v"), dx=dx, dt_min=dt)
    out[f"dx={dx},dt={dt}min"] = {k: r[k] for k in ("range_w400_m", "lag_w400_min")}
r = model.run(os.path.join(here, "ws_v"), k_uniform=True)
T = model.K_SAND * model.B
a = np.sqrt(np.pi * model.S / (model.TP * T))
out["homogeneous K=20: model"] = {k: r[k] for k in ("range_w400_m", "lag_w400_min")}
out["homogeneous K=20: Ferris"] = {"range_w400_m": 2 * model.A0 * np.exp(-a * 400.0),
                                   "lag_w400_min": 400.0 * a * model.TP / (2 * np.pi) * 1440.0}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(json.dumps(out, indent=1))
