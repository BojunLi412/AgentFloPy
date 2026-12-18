"""MCA02: choices the request leaves open, at the calibrated parameters: dispersion without XT3D, default solver
closure for the transport model. Writes open_choices.json (shift of the objective and of the predictions over tol)."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402
from calib_util import clean_binaries  # noqa: E402

ans = json.loads((HERE / "answer.json").read_text())
p = [ans["alpha_l_m"], ans["porosity"]]
k, obs = M.load_inputs()
o = obs[obs["nd"] == 0]


def values(variant):
    s = M.forward(p, k, tag="oc_c", variant=variant)
    r = np.empty(len(o))
    for w in ("MW-1", "MW-2"):
        m = o["well"] == w
        r[m] = (o["conc_mg_L"][m] - M.at_times(s, w, o["day"][m])) / o["sd_mg_L"][m]
    pr = M.forward(p, k, tag="oc_p", horizon="pred", variant=variant)
    return {"phi_min": float(r @ r), "conc_pb1_day200_mg_per_L": float(M.at_times(pr, "PB-1", [200.0])[0]),
            "peak_conc_pb1_mg_per_L": float(pr["PB-1"].max())}


base = values(None)
out = {"base": base}
for v in ("dsp_xt3d_off", "default_ims"):
    x = values(v)
    out[v] = {"values": x, "shift_over_tol": {kk: abs(x[kk] - base[kk]) / (M.TOL[kk][1] * abs(base[kk])) for kk in base}}
(HERE / "open_choices.json").write_text(json.dumps(out, indent=1))
clean_binaries(HERE / "ws")
print(json.dumps(out, indent=1))
