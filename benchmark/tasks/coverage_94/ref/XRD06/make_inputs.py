"""XRD06: generate the input files handed to the solver (inputs/XRD06/).

  wells.csv          name,x_m,y_m,screen_top_m,screen_bottom_m,radius_m,purpose
                     PLANTED DATA PROBLEM: the easting of IW-1 is written 2025.0 (outside the 1,050 m wide
                     model); the request says IW-1 lies 300 m due west of EW-1, i.e. at 202.5.
  operation.csv      start_year,end_year,ew1_rate_m3_per_h
  dioxane_2026.csv   layer,x_m,y_m,dioxane_ug_L at cell centres (cells not listed: 0)
  release_points.csv id,x_m,y_m,z_m : 40 points on a north-south line 150 m upgradient of FW-2

The 2026 plume is the result of a 25-year history run (landfill leachate, farm well FW-2 pumping, no remediation
wells), rounded to 0.01 ug/L.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python make_inputs.py
"""
import shutil
import tempfile
from pathlib import Path

import numpy as np
import flopy
import common as C

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parent.parent / "inputs" / "XRD06"

if __name__ == "__main__":
    INPUTS.mkdir(parents=True, exist_ok=True)
    ws = Path(tempfile.mkdtemp(prefix="xrd06h_", dir=C.tmp_base()))
    c0 = np.zeros((C.NLAY, C.NROW, C.NCOL))
    sim = C.build(ws, [(25 * C.YEAR, 300)], c0, [0.0], remedy_wells=False, save_budget=False)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, (ws / "mfsim.lst").read_text()[-1500:]
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    c = np.round(u.get_data(), 2)
    u.close()
    mu = flopy.utils.HeadFile(str(ws / "gwt.mwt.ucn"), text="CONCENTRATION")
    cw = mu.get_data().ravel()
    mu.close()
    shutil.rmtree(ws, ignore_errors=True)
    c[c < 0.05] = 0.0
    with open(INPUTS / "dioxane_2026.csv", "w") as f:
        f.write("layer,x_m,y_m,dioxane_ug_L\n")
        for k, i, j in zip(*np.nonzero(c)):
            f.write(f"{k + 1},{(j + 0.5) * C.DELTA:.1f},{C.NROW * C.DELTA - (i + 0.5) * C.DELTA:.1f},{c[k, i, j]:.2f}\n")
    rows = ["name,x_m,y_m,screen_top_m,screen_bottom_m,radius_m,purpose"]
    purpose = {"EW-1": "extraction well", "IW-1": "injection well (re-injection of treated water)",
               "FW-2": "farm well (neighbour)"}
    for nm, (x, y, st, sb) in C.WELLS.items():
        xx = 2025.0 if nm == "IW-1" else x          # <- the planted error (202.5 with the decimal point lost)
        rows.append(f"{nm},{xx:.1f},{y:.1f},{st:.1f},{sb:.1f},{C.RADIUS},{purpose[nm]}")
    (INPUTS / "wells.csv").write_text("\n".join(rows) + "\n")
    (INPUTS / "operation.csv").write_text("start_year,end_year,ew1_rate_m3_per_h\n0,5,12\n5,15,9\n")
    xr = C.WELLS["FW-2"][0] - 150.0
    pts = ["id,x_m,y_m,z_m"] + [f"P{n + 1:02d},{xr:.1f},{C.WELLS['FW-2'][1] - 48.75 + 2.5 * n:.2f},24.0" for n in range(40)]
    (INPUTS / "release_points.csv").write_text("\n".join(pts) + "\n")
    print("plume cells", int((c > 0).sum()), "max by layer", [float(c[k].max()) for k in range(C.NLAY)])
    for nm in C.WELLS:
        print(nm, [(tuple(v + 1 for v in cc), a, b) for cc, a, b in C.well_cells(nm)],
              "start conc in its cells", [float(c[cc]) for cc, _, _ in C.well_cells(nm)])
    print("FW-2 pumped-water concentration at the end of the history run:", [round(float(v), 2) for v in cw])
    print("extent > 1 ug/L: columns", np.where((c > 1).any(axis=(0, 1)))[0][[0, -1]] + 1, "rows", np.where((c > 1).any(axis=(0, 2)))[0][[0, -1]] + 1)
