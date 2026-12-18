"""MFL01 verification: staircase-position sensitivity, standard vs Newton formulation."""
import json, os, re, sys, importlib.util
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {}
for s in (-25.0, -10.0, 10.0, 25.0):
    out[f"trace shifted {s} m"] = model.run(os.path.join(here, "ws_v"), shift=s)
# standard (non-Newton) formulation
src = open(os.path.join(here, "model.py")).read().replace(', newtonoptions="newton"', "")
open(os.path.join(here, "_model_std.py"), "w").write(src)
spec = importlib.util.spec_from_file_location("mstd", os.path.join(here, "_model_std.py"))
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
out["standard formulation"] = m.run(os.path.join(here, "ws_v"))
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(json.dumps(out, indent=1))
