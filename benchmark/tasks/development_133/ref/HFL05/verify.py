"""HFL05 verification: monotone scan, forward check at Q*, tighter solver closure, and the location of the
controlling (highest) footprint cell."""
import json, os
import numpy as np
import model
here = os.path.dirname(os.path.abspath(__file__))
q = json.load(open(os.path.join(here, "answer.json")))["Q_total_gpm"]
out = {"scan Q -> max footprint head": {Q: model.maxhead(os.path.join(here, "ws_v"), Q) for Q in (0, 200, 400, 600, 700)},
       "max head at Q*": model.maxhead(os.path.join(here, "ws_v"), q),
       "max head at 0.99 Q*": model.maxhead(os.path.join(here, "ws_v"), 0.99 * q)}
h, ins = model.maxhead(os.path.join(here, "ws_v"), q, full=True)
i, j = np.unravel_index(np.argmax(np.where(ins, h, -1e9)), h.shape)
out["controlling cell centre (x, y)"] = [(j + 0.5) * model.D, model.LY - (i + 0.5) * model.D]
model_ims = open(os.path.join(here, "model.py")).read()
src = model_ims.replace("outer_dvclose=1e-6, inner_dvclose=1e-7", "outer_dvclose=1e-8, inner_dvclose=1e-9")
open(os.path.join(here, "_model_tight.py"), "w").write(src)
import importlib.util
spec = importlib.util.spec_from_file_location("mt", os.path.join(here, "_model_tight.py"))
mt = importlib.util.module_from_spec(spec); spec.loader.exec_module(mt)
try:
    out["Q* with dvclose 1e-8"] = mt.optimise(os.path.join(here, "ws_v"))
except AssertionError as e:
    out["Q* with dvclose 1e-8"] = f"failed: {e}"
src = model_ims.replace(', newtonoptions="newton"', "")
open(os.path.join(here, "_model_std.py"), "w").write(src)
spec = importlib.util.spec_from_file_location("ms", os.path.join(here, "_model_std.py"))
ms = importlib.util.module_from_spec(spec); spec.loader.exec_module(ms)
try:
    out["Q* with standard (non-Newton) formulation"] = ms.optimise(os.path.join(here, "ws_v"))
except AssertionError as e:
    out["Q* with standard (non-Newton) formulation"] = f"failed: {e}"
h, ins = model.maxhead(os.path.join(here, "ws_v"), q, full=True)
out["min head in well cells at Q* (aquifer bottom -4 m)"] = float(min(h[int((model.LY - y) // model.D), int(x // model.D)] for x, y in model.WELLS))
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(json.dumps(out, indent=1))
