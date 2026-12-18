"""HFL01 verification: monotonic response over the stated range, forward check at the fitted K,
and re-calibration with the standard (non-Newton) formulation."""
import json, os, importlib.util
import model
here = os.path.dirname(os.path.abspath(__file__))
ref = json.load(open(os.path.join(here, "answer.json")))["K_m_per_d"]
out = {"scan K -> h_obs": {K: model.forward(os.path.join(here, "ws_v"), K) for K in (2.5, 3, 4, 6, 10, 20, 40, 60)},
       "h_obs at fitted K": model.forward(os.path.join(here, "ws_v"), ref)}
src = open(os.path.join(here, "model.py")).read().replace(', newtonoptions="newton"', "")
open(os.path.join(here, "_model_std.py"), "w").write(src)
spec = importlib.util.spec_from_file_location("mstd", os.path.join(here, "_model_std.py"))
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
out["K fitted with standard formulation"] = m.calibrate(os.path.join(here, "ws_v"))
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(json.dumps(out, indent=1))
