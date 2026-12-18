"""MFL01 reference for the fixed request text (text fix 2026-11-16).

Two-layer steady model with a diagonal fault (HFB) that cuts only the sandstone (layer 2). The fixed text keeps the
prescribed face rule (a barrier on every face between two cells whose centres lie on opposite sides of the trace:
a closed staircase) and adds the length scaling: the hydraulic characteristic K/width is multiplied by trace
length / total length of the barrier faces, so that the staircase passes the same flow as the straight fault.

Formulation: MODFLOW 6 standard (no NEWTON), the default; every cell stays wet. This is the configuration of the
register's accepted alternative (42.2326 / 36.0661 / 4795.76).

Run:  python model_fixed.py      (writes ./ws_fixed/ and ./answer_fixed.json next to this file)
"""
import json
import os
import time

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
LX, LY = 3000.0, 2000.0
KF, WF = 0.001, 0.25                       # gouge K (m/d) and width (m)
P0, P1 = (880.0, 0.0), (2180.0, 2000.0)    # fault trace
QW = 2000.0
WELL = (2475.0, 1025.0)
OBS = {"h_obsW_m": (1225.0, 1425.0), "h_obsE_m": (2025.0, 575.0)}


def side(x, y, shift=0.0):
    (x0, y0), (x1, y1) = P0, P1
    x0 += shift
    x1 += shift
    return np.sign((x1 - x0) * (y - y0) - (y1 - y0) * (x - x0))


def fault_faces(xc, yc, faces="both", shift=0.0):
    """Faces between cells whose centres are on opposite sides of the trace; returns (column faces, row faces)."""
    nrow, ncol = len(yc), len(xc)
    X, Y = np.meshgrid(xc, yc)
    S = side(X, Y, shift)
    assert not (S == 0).any(), "a cell centre lies exactly on the trace"
    colf = [((i, j), (i, j + 1)) for i in range(nrow) for j in range(ncol - 1) if S[i, j] != S[i, j + 1]]
    rowf = [((i, j), (i + 1, j)) for i in range(nrow - 1) for j in range(ncol) if S[i, j] != S[i + 1, j]]
    if faces == "col":                     # trap: open staircase
        rowf = []
    return colf, rowf


def run(ws, scaling="global", newton=False, faces="both", layers=(1,), shift=0.0, refine=1, dvclose=1e-8):
    """scaling: 'global' (the fixed text), 'none' (K/width on every face, the original reference) or 'perface'.
    refine: 1 = the prescribed 50 m grid. For refine > 1 (grid check only) every cell is split refine x refine,
    except that the westernmost and easternmost columns keep their 50 m width, because the request defines the
    fixed-head strip and the river as those columns."""
    d = 50.0 / refine
    nrow = int(round(LY / d))
    delr = np.array([50.0] + [d] * (58 * refine) + [50.0])
    ncol = len(delr)
    xe = np.concatenate([[0.0], np.cumsum(delr)])
    xc = 0.5 * (xe[:-1] + xe[1:])
    yc = LY - (np.arange(nrow) + 0.5) * d
    rc = lambda x, y: (int((LY - y) // d), int(np.searchsorted(xe, x, side="right") - 1))
    sim = flopy.mf6.MFSimulation(sim_name="mfl01", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=dvclose, inner_dvclose=dvclose / 10.0,
                         linear_acceleration="bicgstab", outer_maximum=500, inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="newton" if newton else None)
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=nrow, ncol=ncol, delr=delr, delc=d, top=50.0, botm=[20.0, -40.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=[3.0, 10.0], k33=[0.3, 1.0])
    flopy.mf6.ModflowGwfic(gwf, strt=40.0)
    chd = [[(k, i, 0), 46.0] for k in range(2) for i in range(nrow)] + [[(0, i, ncol - 1), 30.0] for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=0.200 / 365.0)
    wi, wj = rc(*WELL)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(1, wi, wj), -QW]])

    colf, rowf = fault_faces(xc, yc, faces, shift)
    L_trace = float(np.hypot(P1[0] - P0[0], P1[1] - P0[1]))          # 2385.37 m
    L_faces = d * (len(colf) + len(rowf))                            # 3250 m on the 50 m grid (40 + 25 faces)
    hc0 = KF / WF                                                    # K/width = 0.004 1/d
    if scaling == "global":
        hcc = hcr = hc0 * L_trace / L_faces                          # 0.0029358 1/d on the 50 m grid
    elif scaling == "none":
        hcc = hcr = hc0
    elif scaling == "perface":                                       # |n_face . n_fault|
        hcc, hcr = hc0 * abs(P1[1] - P0[1]) / L_trace, hc0 * abs(P1[0] - P0[0]) / L_trace
    else:
        raise ValueError(scaling)
    spd = [[(k, *a), (k, *b), hcc] for k in layers for a, b in colf]
    spd += [[(k, *a), (k, *b), hcr] for k in layers for a, b in rowf]
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=spd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MODFLOW 6 did not end normally"

    h = gwf.output.head().get_data()
    out = {}
    for k, (x, y) in OBS.items():
        i, j = rc(x, y)
        out[k] = float(h[1, i, j])                                   # layer-2 cell containing the point
    c = gwf.output.budget().get_data(text="CHD")[0]
    east = [1 + i * ncol + ncol - 1 for i in range(nrow)]            # layer-1 river column (1-based node numbers)
    out["q_river_m3_per_d"] = float(-c["q"][np.isin(c["node"], east)].sum())
    info = {"n_col_faces": len(colf), "n_row_faces": len(rowf), "L_trace_m": L_trace, "L_faces_m": L_faces,
            "hydchr_K_over_w": hc0, "hydchr_col_faces": hcc, "hydchr_row_faces": hcr,
            "min_head_layer1_m": float(h[0].min()), "newton": bool(newton)}
    return out, info


if __name__ == "__main__":
    t0 = time.time()
    ans, info = run(os.path.join(HERE, "ws_fixed"))
    info["runtime_s"] = round(time.time() - t0, 1)
    print(json.dumps(ans, indent=1))
    print(json.dumps(info, indent=1))
    with open(os.path.join(HERE, "answer_fixed.json"), "w") as f:
        json.dump(ans, f, indent=1)
