import json, os, numpy as np
from scipy.optimize import brentq
from model import run, clean, RIV, CAN, QIN, QMIN, HG, DX, NCOL
here = os.path.dirname(os.path.abspath(__file__))
ref = run(os.path.join(here, "verify_runs", "ref"))

def march(q0, p, L, nre):
    """Disconnected-seepage marching: each reach loses rhk*w*L*(d+rbth)/rbth, d = Manning depth of the mean reach flow."""
    q, tot = q0, 0.0
    for _ in range(nre):
        def f(qo):
            qm = max(0.5 * (q + qo), 0.0)
            d = (qm * p["n"] / (p["w"] * p["s"] ** 0.5)) ** 0.6
            return q - qo - p["rhk"] * p["w"] * L * (d + p["rbth"]) / p["rbth"] / 86400.0
        qo = brentq(f, -0.5, q)
        tot += q - qo; q = qo
    return q, tot * 86400.0
q_hg, s_up = march(QIN, RIV, DX, HG)
qdiv = q_hg - QMIN
q_end, s_can = march(qdiv, CAN, DX * np.sqrt(2), CAN["nre"])
q_g, s_dn = march(QMIN, RIV, DX, 40 - HG)
out = {"reference": ref,
       "semi_analytical_disconnected": {"canal_diversion_m3_per_s": qdiv, "canal_seepage_m3_per_d": s_can, "river_gauge_m3_per_s": q_g},
       "check_heads_below_beds": ref["_max_head_under_river"] < RIV["rtp1"] - 39 * DX * RIV["s"] - RIV["rbth"]}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2, default=float)
print(json.dumps(out, indent=1, default=float))
