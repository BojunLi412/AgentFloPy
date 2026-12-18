"""HRD03: generate the model that is handed to the solver (inputs/HRD03/model/) and the design files.

The handed-over model is a calibrated steady-state flow model of the site on a quadtree-refined DISV grid
(one layer, water-table aquifer, heterogeneous K, uneven base, fixed heads west and east, recharge).
It contains no funnel, no gate and no transport.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python make_inputs.py [refine_gate]
`refine_gate` (default 0) adds extra quadtree levels around the gate; it is used only by verify.py to build a
finer copy of the model (written elsewhere), never for the handed-over files.
"""
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import flopy
from flopy.discretization import StructuredGrid
from flopy.utils.gridgen import Gridgen

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parent.parent / "inputs" / "HRD03"
BIN = "/opt/agentflopy/envs/flopy/bin"

LX, LY, D0 = 200.0, 120.0, 8.0
TOP = 12.0
RCH = 0.0005                      # m/d
# design geometry (also written to funnel_and_gate.csv)
XW = 110.0                        # funnel line
WING_S, WING_N = (40.0, 57.0), (63.0, 80.0)
GATE = (110.0, 57.0, 114.0, 63.0)                 # x0, y0, x1, y1 : 4 m thick, 6 m wide
SOURCE = (40.0, 52.0, 48.0, 68.0)
CW = (117.25, 60.25)              # compliance well CW-1 (a cell centre of the 0.5 m cells)
X_REL = 70.0


def box(x0, y0, x1, y1):
    return [[[(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]]]


def fields(xc, yc):
    """Deterministic smooth K (m/d) and base elevation (m) at cell centres."""
    rng = np.random.default_rng(20261007)
    lnk = np.zeros_like(xc)
    for _ in range(40):
        kx, ky = rng.normal(0, 1 / 22.0, 2)
        ph = rng.uniform(0, 2 * np.pi)
        lnk += np.cos(2 * np.pi * (kx * xc + ky * yc) + ph)
    lnk = 0.35 * lnk / np.sqrt(20.0)
    k = np.exp(np.log(7.0) + lnk)
    # a sandier strip that crosses the site obliquely
    strip = np.exp(-((yc - (38.0 + 0.22 * xc)) / 9.0) ** 2)
    k = k * (1.0 + 1.2 * strip)
    botm = 0.8 + 0.5 * np.sin(xc / 37.0) * np.cos(yc / 29.0) + 0.004 * (yc - 60.0)
    return np.round(k, 3), np.round(botm, 3)


def build(out_dir, refine_gate=0, write_aux=True):
    out_dir = Path(out_dir)
    tmp = tempfile.mkdtemp(prefix="hrd03gg_", dir=os.environ.get("RD_TMP") if os.path.isdir(os.environ.get("RD_TMP", "")) else None)
    ncol, nrow = int(LX / D0), int(LY / D0)
    sg = StructuredGrid(delc=np.full(nrow, D0), delr=np.full(ncol, D0), top=np.full((nrow, ncol), TOP),
                        botm=np.zeros((1, nrow, ncol)), nlay=1)
    g = Gridgen(sg, model_ws=tmp, exe_name=f"{BIN}/gridgen")
    g.add_refinement_features(box(24, 32, 160, 88), "polygon", 2, [0])          # 2 m corridor
    g.add_refinement_features(box(96, 32, 128, 88), "polygon", 3, [0])          # 1 m around the funnel
    g.add_refinement_features(box(106, 54, 120, 66), "polygon", 4 + refine_gate, [0])   # 0.5 m around the gate
    g.build(verbose=False)
    gp = g.get_gridprops_disv()
    shutil.rmtree(tmp, ignore_errors=True)
    ncpl = gp["ncpl"]
    xc = np.array([c[1] for c in gp["cell2d"]])
    yc = np.array([c[2] for c in gp["cell2d"]])
    k, botm = fields(xc, yc)
    verts = gp["vertices"]
    vx = np.array([v[1] for v in verts])
    xmin = np.array([min(vx[c[4:4 + c[3]]]) for c in gp["cell2d"]])
    xmax = np.array([max(vx[c[4:4 + c[3]]]) for c in gp["cell2d"]])
    west = np.where(xmin < 1e-6)[0]
    east = np.where(xmax > LX - 1e-6)[0]
    chd = [((0, int(i)), round(9.70 + 0.0025 * (yc[i] - 60.0), 4)) for i in west]
    chd += [((0, int(i)), round(8.30 + 0.0015 * (yc[i] - 60.0), 4)) for i in east]

    sim = flopy.mf6.MFSimulation(sim_name="site", sim_ws=str(out_dir), exe_name=f"{BIN}/mf6")
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="site", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="site.ims", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=1e-7,
                               outer_maximum=200, inner_maximum=500, linear_acceleration="BICGSTAB",
                               complexity="MODERATE")
    sim.register_ims_package(ims, ["site"])
    flopy.mf6.ModflowGwfdisv(gwf, nlay=1, ncpl=ncpl, nvert=gp["nvert"], top=TOP, botm=botm, vertices=verts,
                             cell2d=gp["cell2d"], length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=k, xt3doptions="XT3D", save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=9.5)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD")
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH, pname="RCH")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="site.hds", budget_filerecord="site.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    if write_aux:
        aux = out_dir.parent
        rows = ["name,x1_m,y1_m,x2_m,y2_m,note",
                f"wing_south,{XW},{WING_S[0]},{XW},{WING_S[1]},sheet-pile wing wall",
                f"wing_north,{XW},{WING_N[0]},{XW},{WING_N[1]},sheet-pile wing wall",
                f"gate_side_south,{GATE[0]},{GATE[1]},{GATE[2]},{GATE[1]},sheet-pile side wall of the gate box",
                f"gate_side_north,{GATE[0]},{GATE[3]},{GATE[2]},{GATE[3]},sheet-pile side wall of the gate box"]
        (aux / "funnel_walls.csv").write_text("\n".join(rows) + "\n")
        gj = {"type": "FeatureCollection", "features": [
            {"type": "Feature", "properties": {"name": "gate", "description": "granular iron fill"},
             "geometry": {"type": "Polygon", "coordinates": [[[GATE[0], GATE[1]], [GATE[2], GATE[1]], [GATE[2], GATE[3]],
                                                             [GATE[0], GATE[3]], [GATE[0], GATE[1]]]]}},
            {"type": "Feature", "properties": {"name": "source_zone", "description": "cells held at the source concentration"},
             "geometry": {"type": "Polygon", "coordinates": [[[SOURCE[0], SOURCE[1]], [SOURCE[2], SOURCE[1]], [SOURCE[2], SOURCE[3]],
                                                             [SOURCE[0], SOURCE[3]], [SOURCE[0], SOURCE[1]]]]}}]}
        (aux / "zones.geojson").write_text(json.dumps(gj, indent=1))
        pts = ["id,x_m,y_m,z_m"] + [f"P{i + 1:02d},{X_REL},{36.5 + i},5.0" for i in range(48)]
        (aux / "release_points.csv").write_text("\n".join(pts) + "\n")
    return sim


if __name__ == "__main__":
    out = INPUTS / "model"
    if out.exists():
        shutil.rmtree(out)
    sim = build(out)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    hds = flopy.utils.HeadFile(str(out / "site.hds"))
    h = hds.get_data()
    hds.close()
    gwf = sim.get_model("site")
    print("cells", gwf.modelgrid.ncpl, "head range", float(h.min()), float(h.max()),
          "min saturated thickness", float((h[0, 0] - gwf.dis.botm.array[0]).min()))
    # remove every output file: the solver receives input files only
    for p in out.iterdir():
        if p.suffix.lower() in (".hds", ".cbc", ".lst", ".grb") or p.name == "mfsim.lst":
            p.unlink()
    print(sorted(p.name for p in out.iterdir()), sum(p.stat().st_size for p in out.iterdir()) / 1e6, "MB")
