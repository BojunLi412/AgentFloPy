"""EHT02 verification: Ogata-Banks (Dirichlet) and flux-inlet (Lapidus-Amundson/van Genuchten) analytical
solutions, grid/time refinement, Dirichlet-inlet variant, and the trap (0.84 entered as J/kg/K)."""
import json, os
import numpy as np
from scipy.special import erfc
from model import *

kb = POR * KTW_W + (1 - POR) * KTS_W
rcb = POR * 4.184e6 + (1 - POR) * RHOS * CS_KJ * 1000
R = rcb / (POR * 4.184e6)
v = Q_DARCY / POR
D = kb * 86400 / (POR * 4.184e6)
x, t = XOBS, TEND
a = (R * x - v * t) / (2 * np.sqrt(D * R * t)); b = (R * x + v * t) / (2 * np.sqrt(D * R * t))
ob = 0.5 * erfc(a) + 0.5 * np.exp(v * x / D) * erfc(b)
# third-type (flux) inlet, semi-infinite (van Genuchten & Alves 1982, A2)
fl = (0.5 * erfc(a) + np.sqrt(v * v * t / (np.pi * D * R)) * np.exp(-a * a)
      - 0.5 * (1 + v * x / D + v * v * t / (D * R)) * np.exp(v * x / D) * erfc(b))
out = {
    "R": R, "v_m_d": v, "D_m2_d": D,
    "ogata_banks_dirichlet": T0 + (TIN - T0) * ob,
    "flux_inlet_analytical": T0 + (TIN - T0) * fl,
    "ref": run(os.path.join(HERE, "v_ref"))["temp_x45m_100d_C"],
    "fine_dx0.25_dt0.25": run(os.path.join(HERE, "v_fine"), dx=0.25, dt=0.25)["temp_x45m_100d_C"],
    "coarse_dx1_dt1": run(os.path.join(HERE, "v_coarse"), dx=1.0, dt=1.0)["temp_x45m_100d_C"],
    "upstream_scheme": run(os.path.join(HERE, "v_up"), scheme="upstream")["temp_x45m_100d_C"],
    "dirichlet_inlet_ctp": run(os.path.join(HERE, "v_ctp"), inlet="ctp")["temp_x45m_100d_C"],
    "trap_cs_0.84_J": run(os.path.join(HERE, "v_trap"), cs=CS_KJ)["temp_x45m_100d_C"],
}
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
