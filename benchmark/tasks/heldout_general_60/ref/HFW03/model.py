"""HFW03 reference: minimum equal pumping rate of four dewatering wells (MAW) that keeps the steady water
table at least 0.5 m below the base of an excavation, with a partial slurry cutoff wall (HFB) between the
pit and a river (RIV).  Primary grid: quadtree DISU from gridgen (40 m base, 5 m around the works), XT3D.

Site (x east, y north, origin SW corner): model 1200 m x 1000 m, unconfined sand top 25 m, base 0 m,
K 20 m/d, recharge 250 mm/yr.  River along the west edge (cells with x < 40 m): stage 18.0 m, bottom 16.5 m,
width 15 m, bed 0.5 m thick with K 0.1 m/d -> C = 0.1 * 15 * L / 0.5 (L = cell length along the river).
East edge (cells with x > 1160 m): CHD 21.0 m.  Pit footprint x 140-200, y 480-520, base 14.0 m -> every cell
centre inside the footprint must have head <= 13.5 m.  Wall: x = 110 m, y 400-600 m, full depth, leaky sheet piling 0.1 m thick with
equivalent K 2e-6 m/s.  Wells: (127.5, 467.5), (212.5, 467.5), (127.5, 532.5), (212.5, 532.5); r 0.15 m, THIEM, full
thickness, equal rates.

Variants: confined (ICELLTYPE 0), hydchr_is_K, riv_cell_area (C from cell area instead of width x length),
          cell_head (well level reported from the GWF cell); kind='dis' with d = 5 / 2.5 gives the DIS verification
grids (40 m river and east-boundary columns, d-sized cells elsewhere)
"""
import argparse
import json
import os
import shutil
from pathlib import Path

import numpy as np
import flopy
from flopy.utils.gridgen import Gridgen
from shapely.geometry import Polygon, Point

HERE = Path(__file__).resolve().parent
RUNROOT = Path(os.environ.get("FW_RUNROOT", "/opt/agentflopy/scratch/bench4_flow_runs"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
GRIDGEN = "/opt/agentflopy/envs/flopy/bin/gridgen"

LX, LY = 1200.0, 1000.0
TOP, BOT = 25.0, 0.0
K = 20.0
RCH = 0.250 / 365.0
RIV_STAGE, RIV_BOT, RIV_W, RIV_K, RIV_T = 18.0, 16.5, 15.0, 0.1, 0.5
H_EAST = 21.0
PIT = (140.0, 200.0, 480.0, 520.0)
TARGET = 13.5
WALL_X, WALL_Y0, WALL_Y1 = 110.0, 400.0, 600.0
WALL_T, WALL_K = 0.1, 2e-6 * 86400.0
WELLS = [(127.5, 467.5), (212.5, 467.5), (127.5, 532.5), (212.5, 532.5)]
RW = 0.15
Q12 = 12.0 * 86.4              # contractor's proposed rate, m3/d per well


def build_grid(kind="disu", d=5.0):
    """Return a dict with cell geometry: xc, yc, x0, x1, y0, y1 (axis-aligned cells), area, and for DISU the
    gridprops for flopy."""
    if kind == "disu":
        cache = RUNROOT / "HFW03" / "gridgen"
        gp_file = cache / "grid.npz"
        base = 40.0
        nc, nr = int(LX / base), int(LY / base)
        if not gp_file.exists():
            cache.mkdir(parents=True, exist_ok=True)
            sim = flopy.mf6.MFSimulation(sim_ws=str(cache))
            gwf = flopy.mf6.ModflowGwf(sim, modelname="base")
            flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nr, ncol=nc, delr=base, delc=base, top=TOP, botm=BOT)
            g = Gridgen(gwf.modelgrid, model_ws=str(cache), exe_name=GRIDGEN)
            g.add_refinement_features([[[(41, 241), (439, 241), (439, 759), (41, 759), (41, 241)]]],
                                      "polygon", 1, range(1))
            g.add_refinement_features([[[(41, 321), (359, 321), (359, 679), (41, 679), (41, 321)]]],
                                      "polygon", 2, range(1))
            g.add_refinement_features([[[(61, 371), (279, 371), (279, 629), (61, 629), (61, 371)]]],
                                      "polygon", 3, range(1))
            g.build(verbose=False)
            gp = g.get_gridprops_disu6()
            np.savez(gp_file, gp=np.array([gp], dtype=object))
        gp = np.load(gp_file, allow_pickle=True)["gp"][0]
        verts = {v[0]: (v[1], v[2]) for v in gp["vertices"]}
        cells = []
        for c in gp["cell2d"]:
            xy = np.array([verts[iv] for iv in c[4:]])
            cells.append((c[1], c[2], xy[:, 0].min(), xy[:, 0].max(), xy[:, 1].min(), xy[:, 1].max()))
        geo = np.array(cells)
        return {"gp": gp, "xc": geo[:, 0], "yc": geo[:, 1], "x0": geo[:, 2], "x1": geo[:, 3],
                "y0": geo[:, 4], "y1": geo[:, 5]}
    # DIS verification grid: 40 m boundary columns (river, east CHD) as in the task, d-sized cells elsewhere
    delr = np.array([40.0] + [d] * int(round((LX - 80.0) / d)) + [40.0])
    n_c, n_r = len(delr), int(round(LY / d))
    xe = np.concatenate([[0.0], np.cumsum(delr)])
    xc = 0.5 * (xe[:-1] + xe[1:])
    yc = LY - (np.arange(n_r) + 0.5) * d
    X, Y = np.meshgrid(xc, yc)
    X0, _ = np.meshgrid(xe[:-1], yc)
    X1, _ = np.meshgrid(xe[1:], yc)
    return {"nrow": n_r, "ncol": n_c, "d": d, "delr": delr, "xc": X.ravel(), "yc": Y.ravel(), "x0": X0.ravel(),
            "x1": X1.ravel(), "y0": Y.ravel() - d / 2, "y1": Y.ravel() + d / 2}


def connections_disu(gp):
    iac, ja = np.array(gp["iac"]), np.array(gp["ja"])
    ptr = np.concatenate([[0], np.cumsum(iac)])
    pairs = []
    for n in range(len(iac)):
        for k in range(ptr[n] + 1, ptr[n + 1]):
            m = ja[k]
            if m > n:
                pairs.append((n, m))
    return pairs


def setup(Q, variant, grid, tag):
    ws = RUNROOT / "HFW03" / tag
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="hfw03", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=500, inner_maximum=500, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="hfw03", save_flows=True, newtonoptions="NEWTON UNDER_RELAXATION")
    xc, yc, x0, x1, y0, y1 = grid["xc"], grid["yc"], grid["x0"], grid["x1"], grid["y0"], grid["y1"]
    nn = len(xc)
    if "gp" in grid:
        gp = dict(grid["gp"])
        gp["top"] = np.full(nn, TOP)
        gp["bot"] = np.full(nn, BOT)
        flopy.mf6.ModflowGwfdisu(gwf, length_units="meters", **gp)
        cid = lambda n: (int(n),)
        pairs = connections_disu(grid["gp"])
        xt3d = True
    else:
        nr, ncl = grid["nrow"], grid["ncol"]
        flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nr, ncol=ncl, delr=grid["delr"], delc=grid["d"], top=TOP, botm=BOT,
                                length_units="meters")
        cid = lambda n: (0, int(n) // ncl, int(n) % ncl)
        pairs = []
        for i in range(nr):
            for j in range(ncl):
                n = i * ncl + j
                if j + 1 < ncl:
                    pairs.append((n, n + 1))
                if i + 1 < nr:
                    pairs.append((n, n + ncl))
        xt3d = False
    ict = 0 if variant == "confined" else 1
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=ict, k=K, xt3doptions=xt3d)
    flopy.mf6.ModflowGwfic(gwf, strt=19.5)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH) if "gp" not in grid else \
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[cid(n), RCH] for n in range(nn)])
    riv = []
    for n in np.where(x0 < 1e-6)[0]:
        L = y1[n] - y0[n]
        c = RIV_K * RIV_W * L / RIV_T
        if variant == "riv_cell_area":
            c = RIV_K * (x1[n] - x0[n]) * L / RIV_T
        riv.append([cid(n), RIV_STAGE, c, RIV_BOT])
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv)
    chd = [[cid(n), H_EAST] for n in np.where(x1 > LX - 1e-6)[0]]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    hyd = WALL_K if variant == "hydchr_is_K" else WALL_K / WALL_T
    hfb = []
    for n, m in pairs:
        # vertical face at x = WALL_X shared by n and m within the wall's y range
        if abs(x1[n] - WALL_X) < 1e-6 and abs(x0[m] - WALL_X) < 1e-6 or abs(x1[m] - WALL_X) < 1e-6 and abs(x0[n] - WALL_X) < 1e-6:
            ylo, yhi = max(y0[n], y0[m]), min(y1[n], y1[m])
            if yhi - ylo > 1e-6 and ylo >= WALL_Y0 - 1e-6 and yhi <= WALL_Y1 + 1e-6:
                hfb.append([cid(n), cid(m), hyd])
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=hfb)
    wcells = []
    for (xw, yw) in WELLS:
        n = int(np.where((x0 < xw) & (x1 > xw) & (y0 < yw) & (y1 > yw))[0][0])
        wcells.append(n)
    pd = [[k, RW, BOT, 19.5, "THIEM", 1] for k in range(4)]
    cd = [[k, 0, cid(n), TOP, BOT, 0.0, 0.0] for k, n in enumerate(wcells)]
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=4, packagedata=pd, connectiondata=cd,
                            perioddata=[[k, "rate", -Q] for k in range(4)], head_filerecord="hfw03.maw.hds")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="hfw03.hds", saverecord=[("HEAD", "LAST")])
    pit = np.where((xc > PIT[0]) & (xc < PIT[1]) & (yc > PIT[2]) & (yc < PIT[3]))[0]
    return sim, gwf, ws, pit, wcells, len(hfb)


def evaluate(Q, variant="reference", grid=None, tag="eval"):
    sim, gwf, ws, pit, wcells, nh = setup(Q, variant, grid, tag)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError(f"MF6 failed {tag} Q={Q}")
    h = gwf.output.head().get_data().ravel()
    hm = gwf.maw.output.head().get_data().ravel()
    wb = float(hm.min())
    if variant == "cell_head":
        wb = float(min(h[n] for n in wcells))
    return float(h[pit].max()), wb, nh, len(pit)


def solve(variant="reference", kind="disu", d=5.0):
    grid = build_grid(kind, d)
    tag = f"{variant}_{kind}{d:g}"
    lo, hi = 100.0, 200.0           # m3/d per well; expand the bracket upward
    assert evaluate(lo, variant, grid, tag)[0] > TARGET
    while evaluate(hi, variant, grid, tag)[0] > TARGET:
        lo, hi = hi, hi * 1.15
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        hm = evaluate(mid, variant, grid, tag)[0]
        if hm > TARGET:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-4 * hi:
            break
    Q = hi
    hp, wb, nh, npit = evaluate(Q, variant, grid, tag)
    hp12, wb12, _, _ = evaluate(Q12, variant, grid, tag)
    return {"Q_min_per_well_L_per_s": Q / 86.4, "min_wellbore_level_12Lps_m": wb12,
            "pit_max_head_12Lps_m": hp12, "pit_max_head_at_Qmin": hp, "min_wellbore_at_Qmin": wb,
            "n_hfb": nh, "n_pit_cells": npit, "ncell": len(grid["xc"])}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    ap.add_argument("--kind", default="disu")
    ap.add_argument("--d", type=float, default=5.0)
    a = ap.parse_args()
    res = solve(a.variant, a.kind, a.d)
    print(json.dumps(res, indent=1))
    if a.variant == "reference" and a.kind == "disu":
        (HERE / "answer.json").write_text(json.dumps(
            {k: res[k] for k in ("Q_min_per_well_L_per_s", "min_wellbore_level_12Lps_m")}, indent=1))
