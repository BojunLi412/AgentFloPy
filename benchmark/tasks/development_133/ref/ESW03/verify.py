"""ESW03 verification: critical depth closed form (hydraulically wide: yc = (q^2/g)^(1/3)),
grid refinement 50 m -> 25 m -> 10 m, and the steady diffusive-wave ODE dH/dx = -Sf
integrated upstream from yc at the last cell centre."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from model import L, N_MAN, Q, S, W, Z_UP, answer_from, build
here = Path(__file__).parent
res = {"ref_dx50": json.loads((here / "answer.json").read_text())}
for dx in (25.0, 10.0):
    res[f"dx{dx:g}"] = answer_from(*build(here / f"verify_dx{dx:g}", dx=dx))
q = Q / W
yc = (q ** 2 / 9.81) ** (1 / 3)
res["critical_depth_analytic_m"] = yc
res["normal_depth_analytic_m"] = (q * N_MAN / S ** 0.5) ** 0.6
x0 = L - 25.0
sol = solve_ivp(lambda x, H: [-(q * N_MAN / max(H[0] - (Z_UP - S * x), 1e-3) ** (5 / 3)) ** 2],
                [x0, 0.0], [Z_UP - S * x0 + yc], rtol=1e-10, atol=1e-12, dense_output=True)
res["ode_depth_x2525_from_yc_at_last_centre_m"] = float(sol.sol(2525.0)[0] - (Z_UP - S * 2525.0))
(here / "verify.json").write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=2))
