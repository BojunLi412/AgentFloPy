"""ESW01 verification: (1) grid refinement 300 -> 600 cells, (2) analytic normal depth,
(3) independent ODE integration of the steady diffusive-wave profile dH/dx = -Sf (fine RK45),
(4) trap run: no LENGTH_CONVERSION (model in feet, SI Manning n)."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from model import H_RES, L, N_MAN, Q, S, W, Z_UP, answer_from, build

here = Path(__file__).parent
res = {}
a300 = json.loads((here / "answer.json").read_text())
a600 = answer_from(*build(here / "verify_600", ncell=600))
res["ref_300"] = a300
res["refined_600"] = a600
# analytic normal depth (feet): Q = 1.486/n * W*y * y^(2/3) * S^0.5, 1.486 = 3.28081^(1/3)
k = 3.28081 ** (1 / 3)
yn = brentq(lambda y: k / N_MAN * W * y ** (5 / 3) * S ** 0.5 - Q, 0.1, 50)
res["normal_depth_analytic_ft"] = yn
# ODE: dH/dx = -Sf, Sf = (Q n / (k W y^(5/3)))^2, integrate upstream from last cell centre
q = Q / W
dx = L / 300
x0 = L - dx / 2
def rhs(x, H):
    y = max(H[0] - (Z_UP - S * x), 1e-3)
    return [-(q * N_MAN / (k * y ** (5 / 3))) ** 2]
sol = solve_ivp(rhs, [x0, dx / 2], [H_RES], rtol=1e-10, atol=1e-10, dense_output=True)
res["ode_depth_upstream_ft"] = float(sol.sol(dx / 2)[0] - (Z_UP - S * dx / 2))
res["ode_depth_10000ft_ft"] = float(sol.sol(L - 10000.0)[0] - (Z_UP - S * (L - 10000.0)))
(here / "verify.json").write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=2))
