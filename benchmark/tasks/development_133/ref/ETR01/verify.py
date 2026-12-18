"""ETR01 verification: analytical third-type (flux) inlet solution (van Genuchten and Alves, 1982),
grid / time-step refinement, and the first-type (Dirichlet) solution for contrast."""
import json
from pathlib import Path

import numpy as np
from scipy.special import erfc, erfcx

import model as m

HERE = Path(__file__).resolve().parent


def third_type(x, t, v, D, R=1.0):
    a = (R * x - v * t) / (2 * np.sqrt(D * R * t))
    b = (R * x + v * t) / (2 * np.sqrt(D * R * t))
    term3 = 0.5 * (1 + v * x / D + v * v * t / (D * R)) * erfcx(b) * np.exp(v * x / D - b * b)
    return 0.5 * erfc(a) + np.sqrt(v * v * t / (np.pi * D * R)) * np.exp(-a * a) - term3


def first_type(x, t, v, D, R=1.0):
    a = (R * x - v * t) / (2 * np.sqrt(D * R * t))
    b = (R * x + v * t) / (2 * np.sqrt(D * R * t))
    return 0.5 * (erfc(a) + erfcx(b) * np.exp(v * x / D - b * b))


if __name__ == "__main__":
    area = np.pi * m.DIAM**2 / 4
    v = m.QPUMP / area / m.POR
    D = m.ALPHA * v
    ana3 = m.C0 * third_type(m.XPORT, m.TOUT, v, D)
    ana1 = m.C0 * first_type(m.XPORT, m.TOUT, v, D)
    ref = json.loads((HERE / "answer.json").read_text())["conc_port_15min_mg_per_L"]
    fine = m.run(HERE / "verify_fine", dx=0.05, dt=0.025)["conc_port_15min_mg_per_L"]
    coarse = m.run(HERE / "verify_coarse", dx=0.2, dt=0.1)["conc_port_15min_mg_per_L"]
    out = {"reference": ref, "analytical_third_type": ana3, "analytical_first_type": ana1,
           "fine_dx0.05_dt0.025": fine, "coarse_dx0.2_dt0.1": coarse,
           "rel_err_vs_analytical": (ref - ana3) / ana3, "rel_change_fine": (fine - ref) / ref}
    (HERE / "verification.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
