"""ETR03 verification: steady third-type solution with first-order loss lambda*R; refinement; longer run."""
import json
from pathlib import Path
import numpy as np
import model as m

HERE = Path(__file__).resolve().parent


def steady(x, v, D, k):
    u = np.sqrt(v * v + 4 * k * D)
    return 2 * v / (v + u) * np.exp((v - u) * x / (2 * D))


v = m.K * m.GRAD / m.POR
D = m.ALPHA * v
lam = np.log(2) / (m.THALF_YR * 365.25)
R = 1 + m.RHOB * m.KD / m.POR
ana = m.C0 * steady(m.XWELL + 1.0, v, D, lam * R)   # inlet face is dx/2 = 1 m upstream of the boundary cell centre
ana0 = m.C0 * steady(m.XWELL, v, D, lam * R)
ref = json.loads((HERE / "answer.json").read_text())["benzene_well_steady_mg_per_L"]
fine = m.run(HERE / "verify_fine", dx=1.0)["benzene_well_steady_mg_per_L"]
longer = m.run(HERE / "verify_long", ttot=40000.0, nstp=400)["benzene_well_steady_mg_per_L"]
out = {"reference": ref, "R": R, "lambda_per_d": lam, "analytical_x151": ana, "analytical_x150": ana0,
       "fine_dx1": fine, "longer_40000d": longer, "rel_err_vs_analytical": (ref - ana) / ana,
       "rel_change_fine": (fine - ref) / ref}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
