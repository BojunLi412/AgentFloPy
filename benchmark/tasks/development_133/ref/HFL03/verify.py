"""HFL03 verification: re-calibration on a finer grid / more time steps and with 12 layers; monotonic scan."""
import json, os
import model
here = os.path.dirname(os.path.abspath(__file__))
sy = json.load(open(os.path.join(here, "answer.json")))["Sy"]
out = {"scan Sy -> s_obs": {s: model.forward(os.path.join(here, "ws_v"), s) for s in (0.02, 0.05, 0.1, 0.2, 0.4)},
       "s_obs at fitted Sy": model.forward(os.path.join(here, "ws_v"), sy)}
out["Sy fine grid (0.5 m, x1.08, 80 steps)"] = model.calibrate(os.path.join(here, "ws_v"), d0=0.5, fac=1.08, nstp=80)
out["Sy coarse grid (2 m, x1.3, 20 steps)"] = model.calibrate(os.path.join(here, "ws_v"), d0=2.0, fac=1.3, nstp=20)
out["Sy with 12 layers of 2.5 m"] = model.calibrate(os.path.join(here, "ws_v"), nlay=12)
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(json.dumps(out, indent=1))
