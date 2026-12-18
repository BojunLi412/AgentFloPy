"""EHT04 verification: Kelvin infinite line source, grid/time refinement, larger domain, and the trap
(60 W/m entered per cell without multiplying by the 25 m length)."""
import json, os
import numpy as np
from scipy.special import exp1
from model import *
kb = POR * KTW_W + (1 - POR) * KTS_W
rc = POR * 4.184e6 + (1 - POR) * RHOS * CS
kap = kb / rc * 86400
out = {
    "kelvin_line_source": Q_WPM / (4 * np.pi * kb) * exp1(ROBS ** 2 / (4 * kap * TEND)),
    "ref": run(os.path.join(HERE, "v_ref"))["temp_drop_r3m_180d_K"],
    "fine_dx0.25_dt0.5": run(os.path.join(HERE, "v_fine"), dx=0.25, n=401, dt=0.5)["temp_drop_r3m_180d_K"],
    "coarse_dx1": run(os.path.join(HERE, "v_coarse"), dx=1.0, n=101)["temp_drop_r3m_180d_K"],
    "domain_200m": run(os.path.join(HERE, "v_big"), dx=0.5, n=401)["temp_drop_r3m_180d_K"],
    "trap_no_length": run(os.path.join(HERE, "v_trap"), rate=-Q_WPM * 86400.0)["temp_drop_r3m_180d_K"],
}
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
