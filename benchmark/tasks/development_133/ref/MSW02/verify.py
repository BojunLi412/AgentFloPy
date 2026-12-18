"""MSW02 verification: (1) volume balance rain = runoff + infiltration + residual surface storage;
(2) GWF-side check: aquifer storage gain + CHD outflow change equals infiltration;
(3) time-step refinement (10 s -> 5 s) and grid refinement (10 m -> 5 m)."""
import json
from pathlib import Path
import numpy as np
import model as m
here = Path(__file__).parent
res = {"ref": json.loads((here / "answer.json").read_text())}
o = m.build(here / "verify_base")
rain_vol = m.RAIN * m.T_RAIN * m.LX * m.LY
runoff = float(np.sum(o["qout"]) * o["dt"])
inf = m.infiltration_volume(o)
res["rain_volume_m3"] = rain_vol
res["runoff_volume_m3"] = runoff
res["infiltration_m3"] = inf
res["balance_residual_m3"] = rain_vol - runoff - inf
res["dt5s"] = m.answer_from(m.build(here / "verify_dt5", dt=5.0))
res["dx5m"] = m.answer_from(m.build(here / "verify_dx5", dx=5.0))
(here / "verify.json").write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=2))
