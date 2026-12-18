"""MSU02 verification. Usage: python verify.py [analytic] [dt] [grid]
analytic: 1-D variant (source over the full width, no well) against Ogata-Banks with retardation, 6 sets.
dt:       all 20 sets with the time step halved.
grid:     all 20 sets on a 12.5 ft grid (x2), same time steps (about 15 minutes); the well sits in the fine
          cell nearest to its coordinates and the concentration of that cell (the pumped water) is compared
xt3d:     all 20 sets with the cross terms of the dispersion tensor switched off.
Results are merged into verify.json."""
import json
import sys
from math import erfc, exp, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as m  # noqa: E402

TOL = json.loads((HERE / "tol.json").read_text())
REF = json.loads((HERE / "answer.json").read_text())
OUTF = HERE / "verify.json"


def save(key, val):
    out = json.loads(OUTF.read_text()) if OUTF.exists() else {}
    out[key] = val
    OUTF.write_text(json.dumps(out, indent=1))


def over_tol(a):
    return {k: abs(a[k] - REF[k]) / (TOL[k][1] * (abs(REF[k]) if TOL[k][0] == "rel" else 1.0)) for k in REF}


def ogata_banks(p, x, t):
    v = p["k"] * (m.H_W - m.H_E) / (m.LX - m.D0) / p["n"]
    r = 1.0 + m.RHOB_G_CM3 * p["kd"] / p["n"]
    dl = p["al"] * v
    a = erfc((x - v * t / r) / (2 * sqrt(dl * t / r)))
    e = v * x / dl
    b = exp(e) * erfc((x + v * t / r) / (2 * sqrt(dl * t / r))) if e < 600 else 0.0
    return m.C_SRC * 0.5 * (a + b)


if __name__ == "__main__":
    what = sys.argv[1:] or ["analytic", "dt"]
    ens = m.read_ensemble()
    if "analytic" in what:
        rows = []
        for i in (0, 4, 8, 11, 15, 19):
            p = ens[i]
            num = m.simulate(p, check_1d=True, refine=1, nstp_mult=2)
            ana = ogata_banks(p, m.WELL_XY[0] - 387.5, m.T_END)   # from the centre of the last source column
            rows.append({"set": i + 1, "numerical_mgL": num, "ogata_banks_mgL": ana, "diff_over_source": (num - ana) / m.C_SRC})
            print(rows[-1], flush=True)
        save("analytic_1d_ogata_banks", rows)
    if "dt" in what:
        c = m.run_ensemble(nstp_mult=2)
        a = m.statistics(c)
        save("time_step_halved", {"answer": a, "change_over_tol": over_tol(a), "c_mgL": [float(x) for x in c]})
        print("dt/2", over_tol(a), flush=True)
    if "grid" in what:
        c = m.run_ensemble(refine=2)
        a = m.statistics(c)
        save("grid_x2", {"answer": a, "change_over_tol": over_tol(a), "c_mgL": [float(x) for x in c]})
        print("grid x2", over_tol(a), flush=True)
    if "xt3d" in what:
        c = m.run_ensemble(xt3d_off=True)
        a = m.statistics(c)
        save("dsp_xt3d_off", {"answer": a, "change_over_tol": over_tol(a)})
        print("xt3d off", over_tol(a), flush=True)
