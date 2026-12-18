"""HFL07 verification: time-step refinement (grid is prescribed) and monthly steps with interpolation."""
import json, os
import model
here = os.path.dirname(os.path.abspath(__file__))
out = {}
for lab, kw in (("dt = 5 d", dict(nstp=146)), ("dt = 2 d", dict(nstp=365)), ("dt = 0.5 d", dict(nstp=1460)),
                ("60 geometric steps x1.05", dict(nstp=60, tsmult=1.05)), ("monthly steps, interpolated", dict(nstp=24))):
    r = model.run(os.path.join(here, "ws_v"), **kw)
    out[lab] = {k: r[k] for k in ("t50_days", "q_spring_365d_m3_per_d", "_q0")}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(json.dumps(out, indent=1))
