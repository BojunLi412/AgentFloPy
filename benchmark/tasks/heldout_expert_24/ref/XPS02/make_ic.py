"""Generate inputs/XPS02/chloride_1990.txt: the pre-development (1990) chloride field (mg/L) of the reference
model, obtained by a long no-pumping spin-up from a fresh aquifer with small time steps (run on a compute node).
The file is a 20 x 160 array (rows = layers top->bottom, columns = west/offshore -> east/inland)."""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as M  # noqa: E402

SPIN_YEARS = int(sys.argv[1]) if len(sys.argv) > 1 else 2400
SPIN_STEPS = int(sys.argv[2]) if len(sys.argv) > 2 else 4 * SPIN_YEARS

if __name__ == "__main__":
    r = M.run_case(os.path.join(HERE, "work", f"ic_spin_{SPIN_YEARS}_{SPIN_STEPS}"), ic_mode="spinup",
                   spin=SPIN_YEARS, spin_nstp=SPIN_STEPS, nforecast=0)
    c = np.clip(r["c_spin"], 0.0, M.CSEA)
    out = os.path.join(M.INP, "chloride_1990.txt")
    hdr = ("pre-development (1 Jan 1990) chloride, mg/L; 20 rows = model layers from top (-20 m) to bottom (-70 m), "
           "2.5 m each; 160 columns = 25-m columns from x = -800 m (open sea) to x = +3200 m (inland)")
    np.savetxt(out, c, fmt="%.2f", header=hdr)
    print("toe at end of spin-up:", r["toe_spin"], "trajectory:", r["trajectory"])
