"""EFW01 verification: closed-form Dupuit solution + grid refinement + trap run.

Dupuit (u = h^2):  K/2 u'' = -R on the recharged strip [a, L-a] (a = half canal-cell width),
u'' = 0 inside the canal half-cells, u(0)=h_w^2, u(L)=h_e^2.  Solved exactly (piecewise quadratic).
"""
import json
from pathlib import Path

import numpy as np

from model import run, L, H_WEST, H_EAST, K, R

HERE = Path(__file__).resolve().parent


def dupuit(a):
    # u(x) = u0 + c x - (R/K) * F(x), F(x) = integral of recharge-weighted ramp (exact piecewise)
    # q(x) = -K/2 u'(x);  q(x) = q0 + R * (min(max(x,a),L-a) - a)   (q0 = flux at x=0, + = eastward)
    # u(L) - u(0) = -2/K * integral_0^L q dx
    def Iq(q0):
        # integral of q over [0, L]
        s = L - 2 * a
        return q0 * L + R * (s * s / 2 + s * a)
    # solve -2/K * Iq(q0) = uL - u0 for q0
    u0, uL = H_WEST ** 2, H_EAST ** 2
    s = L - 2 * a
    q0 = (-(uL - u0) * K / 2 - R * (s * s / 2 + s * a)) / L
    q_west = -q0
    q_east = q0 + R * s
    # max head where q = 0: x = a - q0/R (inside recharge zone)
    xd = a - q0 / R
    # u(xd) = u0 - 2/K * integral_0^xd q dx
    Ixd = q0 * xd + R * (xd - a) ** 2 / 2
    hmax = np.sqrt(u0 - 2 / K * Ixd)
    return {"h_max_m": float(hmax), "q_west_m2_per_d": float(q_west), "q_east_m2_per_d": float(q_east), "x_div": float(xd)}


if __name__ == "__main__":
    out = {}
    for dx in (5.0, 2.5, 1.25):
        out[f"mf6_dx{dx:g}"] = run("reference", dx)
        out[f"dupuit_a{dx/2:g}"] = dupuit(dx / 2)
    out["dupuit_full_recharge"] = dupuit(0.0)
    print(json.dumps(out, indent=1))
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
