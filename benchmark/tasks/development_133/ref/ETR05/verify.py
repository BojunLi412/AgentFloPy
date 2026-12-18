"""ETR05 verification: steady 2-D point-source solution (Bessel K0) in an infinite aquifer; refinement; longer run."""
import json
from pathlib import Path
import numpy as np
from scipy.special import k0e
import model as m

HERE = Path(__file__).resolve().parent
v = m.K * m.GRAD / m.POR
DL, DT = m.AL * v, m.AT * v


def hunt(x, y, mdot):
    z = v / (2 * DL) * np.sqrt(x * x + y * y * DL / DT)
    return mdot / (2 * np.pi * m.POR * m.B * np.sqrt(DL * DT)) * np.exp(v * x / (2 * DL) - z) * k0e(z)


ana = {k: float(hunt(x, y, m.load_g_per_d())) for k, (x, y) in m.WELLS.items()}
ref = json.loads((HERE / "answer.json").read_text())
fine = m.run(HERE / "verify_fine", d=1.0, ttot=8000.0, nstp=80)
longer = m.run(HERE / "verify_long", ttot=16000.0, nstp=100)
out = {"reference": ref, "analytical": ana, "fine_d1m": fine, "longer_16000d": longer,
       "rel_err_vs_analytical": {k: (ref[k] - ana[k]) / ana[k] for k in ref},
       "rel_change_fine": {k: (fine[k] - ref[k]) / ref[k] for k in ref}}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
