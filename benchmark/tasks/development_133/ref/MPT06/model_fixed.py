"""MPT06 reference for the fixed request text (text fix 2026-11-16).

Oblique low-permeability fault between a source area and a supply well, GWF + PRT in one simulation.
The fixed text names (a) the face rule: an HFB entry on every cell face whose two cells have their centres on
opposite sides of the trace (a closed staircase of column faces and row faces), and (b) the length scaling: the
hydraulic characteristic K/width is multiplied by trace length / total length of those faces, so that the
staircase passes the same flow as the straight fault.

Run:  python model_fixed.py      (writes ./ws_fixed/ and ./answer_fixed.json next to this file)
"""
import json
import os
import time

import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25
FT = 0.3048
P = dict(k=20.0, por=0.25, hw=25.0, he=22.0, q=650.0, xw=1110.0, yw=470.0,
         fault_k_ftd=0.05, fault_w_m=1.8, f0=(600.0, 0.0), f1=(900.0, 1000.0))
Lx, Ly = 1500.0, 1000.0


def side(x, y, p):
    """Sign of the cross product: which side of the trace the point (x, y) lies on."""
    (x0, y0), (x1, y1) = p["f0"], p["f1"]
    return np.sign((x1 - x0) * (y - y0) - (y1 - y0) * (x - x0))


def build_run(ws, dx=20.0, scaling="global", nside=10, dvclose=1e-10, faces="all", **kw):
    """scaling: 'global' (the fixed text), 'none' (the original reference), 'perface' (exact per-face factor).
    faces: 'all' (the fixed text) or 'col' (trap: column faces only, an open staircase)."""
    p = dict(P, **kw)
    ncol, nrow = int(round(Lx / dx)), int(round(Ly / dx))
    row = lambda y: int((Ly - y) // dx)
    col = lambda x: int(x // dx)
    cell = lambda x, y: (0, row(y), col(x))
    xc = (np.arange(ncol) + 0.5) * dx
    yc = Ly - (np.arange(nrow) + 0.5) * dx
    X, Y = np.meshgrid(xc, yc)
    S = side(X, Y, p)
    assert not (S == 0).any(), "a cell centre lies exactly on the trace"

    sim = flopy.mf6.MFSimulation(sim_name="mpt06", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=15.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=p["k"], icelltype=0)          # confined
    flopy.mf6.ModflowGwfic(gwf, strt=23.5)
    chd = [((0, i, 0), p["hw"]) for i in range(nrow)] + [((0, i, ncol - 1), p["he"]) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    # --- fault: closed staircase of faces between cells whose centres are on opposite sides of the trace
    col_faces, row_faces = [], []
    for i in range(nrow):
        for j in range(ncol):
            if j + 1 < ncol and S[i, j] != S[i, j + 1]:
                col_faces.append(((0, i, j), (0, i, j + 1)))     # face between two columns (normal along x)
            if faces == "all" and i + 1 < nrow and S[i, j] != S[i + 1, j]:
                row_faces.append(((0, i, j), (0, i + 1, j)))     # face between two rows (normal along y)
    (x0, y0), (x1, y1) = p["f0"], p["f1"]
    L_trace = float(np.hypot(x1 - x0, y1 - y0))                  # 1044.03 m
    L_faces = dx * (len(col_faces) + len(row_faces))             # 1300 m on the 20 m grid
    hc0 = p["fault_k_ftd"] * FT / p["fault_w_m"]                 # K/width = 0.008467 1/d
    if scaling == "global":
        hcc = hcr = hc0 * L_trace / L_faces                      # 0.006800 1/d on the 20 m grid
    elif scaling == "none":
        hcc = hcr = hc0
    elif scaling == "perface":                                   # |n_face . n_fault|
        hcc, hcr = hc0 * abs(y1 - y0) / L_trace, hc0 * abs(x1 - x0) / L_trace
    else:
        raise ValueError(scaling)
    hfb = [(a, b, hcc) for a, b in col_faces] + [(a, b, hcr) for a, b in row_faces]
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=hfb)

    wc = cell(p["xw"], p["yw"])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(wc, -p["q"])])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=dvclose, inner_dvclose=dvclose / 10.0,
                               outer_maximum=100, inner_maximum=500)
    sim.register_solution_package(ims, ["gwf"])

    # --- particles: 10 m lattice starting 5 m inside the source area, mid-depth, released at time zero
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=p["por"])
    s = 100.0 / nside
    xs = 200.0 + s / 2 + s * np.arange(nside)
    ys = 450.0 + s / 2 + s * np.arange(nside)
    pts = [(n, cell(x, y), x, y, 7.5) for n, (y, x) in enumerate((y, x) for y in ys for x in xs)]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]},
                            exit_solve_tolerance=1e-6, extend_tracking=True, stop_at_weak_sink=True)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv")
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MODFLOW 6 did not end normally"

    df = pd.read_csv(os.path.join(ws, "prt.csv"))
    wnode = wc[1] * ncol + wc[2] + 1
    term = df[df.ireason == 3].drop_duplicates("irpt", keep="last").set_index("irpt")
    first = df[df.icell == wnode].groupby("irpt").t.min()        # first time in the well cell
    tt = (first - term.trelease.reindex(first.index)) / YR
    ans = {"median_travel_time_yr": float(np.median(tt)), "first_arrival_yr": float(tt.min())}
    info = {"n_released": len(pts), "n_captured": int(len(first)),
            "status": {int(a): int(b) for a, b in term.istatus.value_counts().items()},
            "n_col_faces": len(col_faces), "n_row_faces": len(row_faces),
            "L_trace_m": L_trace, "L_faces_m": L_faces, "hydchr_K_over_w": hc0,
            "hydchr_col_faces": hcc, "hydchr_row_faces": hcr}
    return ans, info


if __name__ == "__main__":
    t0 = time.time()
    ans, info = build_run(os.path.join(HERE, "ws_fixed"))
    info["runtime_s"] = round(time.time() - t0, 1)
    print(json.dumps(ans, indent=1))
    print(json.dumps(info, indent=1))
    assert info["n_captured"] == info["n_released"] == 100
    with open(os.path.join(HERE, "answer_fixed.json"), "w") as f:
        json.dump(ans, f, indent=1)
