"""XRD05: generate what is handed to the solver (inputs/XRD05/).

  model/                 calibrated steady-state flow model of the site (feet, days), text input files only
  benzene_2026.csv       benzene in groundwater at the start: layer,row,column,benzene_ug_L (cells not listed: 0)
  grout_block.geojson    footprint of the jet-grout block that will seal the window in the silt (layer 2)
  release_points.csv     particle release points in the upper gravel: id,x_ft,y_ft,z_ft

The start plume comes from a 12-year history run of this script (source held at 5,000 ug/L in the upper sand,
open borehole OW-3 and open window, off-site background in the gravel), rounded to 0.1 ug/L.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python make_inputs.py
"""
import json
import shutil
import tempfile
from pathlib import Path

import numpy as np
import flopy
import site_model as S

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parent.parent / "inputs" / "XRD05"

if __name__ == "__main__":
    INPUTS.mkdir(parents=True, exist_ok=True)
    out = INPUTS / "model"
    if out.exists():
        shutil.rmtree(out)
    # ---- the handed-over model, run once to make sure it works
    sim = S.build_flow(out)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    lst = (out / "site.lst").read_text()
    i = lst.rfind("PERCENT DISCREPANCY")
    print("handed-over model with its own solver settings:", " ".join(lst[i:i + 90].split()))
    for p in list(out.iterdir()):
        if p.suffix.lower() in (".hds", ".cbc", ".lst", ".grb", ".bud") or p.name == "mfsim.lst":
            p.unlink()
    # ---- history run for the start plume (tight solver)
    ws = Path(tempfile.mkdtemp(prefix="xrd05h_", dir=S.tmp_base()))
    c0 = np.zeros((S.NLAY, S.NROW, S.NCOL))
    sim = S.build_flow(ws, periods=[(12 * 365.0, 144)], ghb_conc=True)
    S.add_transport(sim, c0, source_cnc=5000.0)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, (ws / "mfsim.lst").read_text()[-1500:]
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    c = np.round(u.get_data(), 1)
    u.close()
    hf = flopy.utils.HeadFile(str(ws / "site.hds"))
    h = hf.get_data()
    hf.close()
    cbc = flopy.utils.CellBudgetFile(str(ws / "site.cbc"), precision="double")
    maw = cbc.get_data(text="MAW")[-1]
    cbc.close()
    shutil.rmtree(ws, ignore_errors=True)
    c[c < 0.5] = 0.0
    with open(INPUTS / "benzene_2026.csv", "w") as f:
        f.write("layer,row,column,benzene_ug_L\n")
        for k, i, j in zip(*np.nonzero(c)):
            f.write(f"{k + 1},{i + 1},{j + 1},{c[k, i, j]:.1f}\n")
    x0, x1 = (S.WIN_COLS[0] - 1) * S.DELTA, S.WIN_COLS[1] * S.DELTA
    y0, y1 = (S.NROW - S.WIN_ROWS[1]) * S.DELTA, (S.NROW - S.WIN_ROWS[0] + 1) * S.DELTA
    gj = {"type": "FeatureCollection", "features": [{
        "type": "Feature", "properties": {"name": "grout_block", "layer": 2,
                                          "note": "x east and y north of the south-west corner of the model, feet"},
        "geometry": {"type": "Polygon", "coordinates": [[[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]]}}]}
    (INPUTS / "grout_block.geojson").write_text(json.dumps(gj, indent=1))
    yrel = (S.NROW - S.REL_ROW + 0.5) * S.DELTA
    rows = ["id,x_ft,y_ft,z_ft"] + [f"R{n + 1:02d},{x0 + 1.25 + 2.5 * n:.2f},{yrel:.1f},{S.REL_Z:.1f}" for n in range(32)]
    (INPUTS / "release_points.csv").write_text("\n".join(rows) + "\n")
    print("files:", sorted(p.name for p in out.iterdir()), round(sum(p.stat().st_size for p in out.iterdir()) / 1e6, 2), "MB")
    print("start plume: cells listed", int((c > 0).sum()), "max by layer", [float(c[k].max()) for k in range(S.NLAY)])
    print("head layer 1: north", round(float(h[0, 0].mean()), 2), "at bulkhead", round(float(h[0, 37].mean()), 2),
          "| gravel north", round(float(h[3, 0].mean()), 2), "river row", round(float(h[3, 39].mean()), 2))
    print("OW-3 flows (to well negative):", [round(float(q), 1) for q in maw["q"]])
    wi, wj = S.EW[0] - 1, S.EW[1] - 1
    print("benzene at EW-1 cells (L3, L4):", c[2, wi, wj], c[3, wi, wj], "at SW-2:", c[2, S.SW[0] - 1, S.SW[1] - 1])
