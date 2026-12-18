"""EHT01 verification: erfc solution, grid/time refinement, and the trap run (W/m/K used as J/d/m/K)."""
import json, os
import numpy as np
from scipy.special import erfc
from model import run, HERE, POR, KTS_W, KTW_W, RHOS, CS, T0, TS, TEND, ZOBS

k = POR * KTW_W + (1 - POR) * KTS_W
rc = POR * 1000 * 4184 + (1 - POR) * RHOS * CS
kap = k / rc * 86400
out = {
    "analytical_surface_at_0": T0 + (TS - T0) * erfc(ZOBS / np.sqrt(4 * kap * TEND)),
    "analytical_surface_at_top_cell_centre": T0 + (TS - T0) * erfc((ZOBS - 0.025) / np.sqrt(4 * kap * TEND)),
    "ref": run(os.path.join(HERE, "v_ref"))["temp_1p5m_60d_C"],
    "fine_dz0.025_dt0.25": run(os.path.join(HERE, "v_fine"), dz=0.025, dt=0.25)["temp_1p5m_60d_C"],
    "coarse_dz0.1_dt1": run(os.path.join(HERE, "v_coarse"), dz=0.1, dt=1.0)["temp_1p5m_60d_C"],
    "deep_20m": run(os.path.join(HERE, "v_deep"), depth=20.0)["temp_1p5m_60d_C"],
    "trap_no_86400": run(os.path.join(HERE, "v_trap"), wpk=1.0)["temp_1p5m_60d_C"],
}
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
