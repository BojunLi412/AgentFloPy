"""MSW03 verification: time-step (0.1 h -> 0.05 h) and grid (200 m -> 100 m) refinement; volume balance
(inflow volume - outflow volume = storage gain over 72 h, from the CHF listing file); base-flow check:
upstream depth at t=0 equals the normal depth of 30 m3/s in the compound section (MF6 composite conveyance
= sum over the 7 segments of A_i R_i^(2/3) / n_i)."""
import json, re
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import model as m
from swio import read_dv
here = Path(__file__).parent
res = {"ref": json.loads((here / "answer.json").read_text())}
res["dt0.05h"] = m.answer_from(m.build(here / "verify_dt005", dt=0.05))
res["dx100m"] = m.answer_from(m.build(here / "verify_dx100", dx=100.0))
# normal depth for base flow with segment conveyance
st, ht = np.array(m.STATIONS), np.array(m.HEIGHTS)
def conv(d):
    K = 0.0
    for i in range(len(st) - 1):
        x0, x1, h0, h1 = st[i], st[i + 1], ht[i], ht[i + 1]
        # wetted part of segment
        xs = np.linspace(x0, x1, 2001)
        hs = np.interp(xs, [x0, x1], [h0, h1])
        dep = np.clip(d - hs, 0, None)
        A = np.trapezoid(dep, xs)
        wet = dep > 0
        if A <= 0:
            continue
        seglen = np.hypot(x1 - x0, h1 - h0) * wet.mean()
        n = m.N_FP if m.SEG_IS_FP[i] else m.N_MAIN
        K += A / n * (A / seglen) ** (2 / 3)
    return K
yn = brentq(lambda d: conv(d) * m.S ** 0.5 - m.Q_BASE, 0.05, 6)
_, v = read_dv(here / "run" / "chf.stg")
bot0 = m.Z_UP - m.S * 100.0
res["normal_depth_base_flow_m"] = yn
res["model_depth_cell1_t0_m"] = float(v[0][2][0] - bot0)
txt = (here / "run" / "chf.lst").read_text()
blk = txt[txt.rfind("VOLUME BUDGET FOR ENTIRE MODEL"):]
def term(name):
    r = re.findall(rf"\b{name}\s*=\s*([-\d.E+]+)\s+{name}\s*=", blk)
    return [float(x) for x in r]
res["cum_FLW_in,out_m3"] = term("FLW")
res["cum_CHD_in,out_m3"] = term("CHD")
res["cum_STO_in,out_m3"] = term("STO")
(here / "verify.json").write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=2))
