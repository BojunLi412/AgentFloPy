"""HFL02 verification: forward check, monotone response, time-step refinement of the calibration."""
import json, os
import model
here = os.path.dirname(os.path.abspath(__file__))
kf = json.load(open(os.path.join(here, "answer.json")))["K_gouge_m_per_d"]
out = {"scan kf -> s_obsW": {k: model.forward(os.path.join(here, "ws_v"), k) for k in (1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 1.0)},
       "s_obsW at fitted kf": model.forward(os.path.join(here, "ws_v"), kf),
       "kf with 10 time steps": model.calibrate(os.path.join(here, "ws_v"), nstp=10),
       "kf with 100 time steps": model.calibrate(os.path.join(here, "ws_v"), nstp=100)}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(json.dumps(out, indent=1))
