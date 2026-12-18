"""XRD04: generate the input files handed to the solver (inputs/XRD04/).

  k_bulk_mps.asc    ESRI ASCII grid of the bulk hydraulic conductivity (m/s); first data row = northern row
  tce_2025.csv      TCE in fracture water in 2025 (ug/L) at every cell centre, columns x_m,y_m,tce_ug_L,
                    sorted by y ascending (south first), then x ascending
  pumping.csv       pumping schedule of EW-1: start_year,end_year,rate_L_per_min

The 2025 plume is the result of a 40-year history run with a constant-concentration source in the fractures
(same dual-porosity parameters as the reference), rounded to 0.1 ug/L; values below 0.5 ug/L are set to 0.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python make_inputs.py
"""
import shutil
import tempfile
from pathlib import Path

import numpy as np
import flopy
import common as C

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parent.parent / "inputs" / "XRD04"
SRC_ROWS, SRC_COLS, C_SRC = range(19, 22), range(18, 21), 8000.0     # 0-based: rows 20-22, columns 19-21
T_HIST = 40.0 * C.YEAR


def history():
    ws = Path(tempfile.mkdtemp(prefix="xrd04h_", dir=C.tmp_base()))
    k = C.k_field()
    c0 = np.zeros((C.NROW, C.NCOL))
    cnc = {0: [((i, j), C_SRC) for i in SRC_ROWS for j in SRC_COLS]}
    sim = C.build(ws, k, [(T_HIST, 480)], c0, cnc=cnc, save_every=480)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    c = u.get_data()[0]
    u.close()
    m = flopy.utils.HeadFile(str(ws / "gwt.cim"), text="CIM")
    cim = m.get_data()[0]
    m.close()
    hf = flopy.utils.HeadFile(str(ws / "gwf.hds"))
    h = hf.get_data()[0]
    hf.close()
    shutil.rmtree(ws, ignore_errors=True)
    return k, c, cim, h


if __name__ == "__main__":
    INPUTS.mkdir(parents=True, exist_ok=True)
    k, c, cim, h = history()
    c = np.round(c, 1)
    c[c < 0.5] = 0.0
    # 1. conductivity grid (ESRI ASCII, north row first)
    with open(INPUTS / "k_bulk_mps.asc", "w") as f:
        f.write(f"ncols {C.NCOL}\nnrows {C.NROW}\nxllcorner 0.0\nyllcorner 0.0\ncellsize {C.DELTA}\nNODATA_value -9999\n")
        for row in k:
            f.write(" ".join(f"{v:.3e}" for v in row) + "\n")
    # 2. plume table, south row first
    with open(INPUTS / "tce_2025.csv", "w") as f:
        f.write("x_m,y_m,tce_ug_L\n")
        for i in range(C.NROW - 1, -1, -1):
            y = C.NROW * C.DELTA - (i + 0.5) * C.DELTA
            for j in range(C.NCOL):
                f.write(f"{(j + 0.5) * C.DELTA:.1f},{y:.1f},{c[i, j]:.1f}\n")
    # 3. pumping schedule
    (INPUTS / "pumping.csv").write_text("start_year,end_year,rate_L_per_min\n0,5,75\n5,12,50\n")
    print("K m/s range", k.min(), k.max(), "geometric mean", np.exp(np.log(k).mean()))
    print("plume: max", c.max(), "cells > 10 ug/L", int((c > 10).sum()), "cells > 1000", int((c > 1000).sum()))
    for thr in (1000, 100, 10):
        jj = np.where((c > thr).any(axis=0))[0]
        ii = np.where((c > thr).any(axis=1))[0]
        print(f"  > {thr}: columns {jj.min() + 1}-{jj.max() + 1}, rows {ii.min() + 1}-{ii.max() + 1}")
    print("matrix/fracture concentration ratio along the plume axis (row 21):",
          [round(float(cim[20, j] / max(c[20, j], 1e-9)), 2) for j in (22, 30, 40, 50, 60)])
    print("head range", float(h.min()), float(h.max()))
