"""HSP06 reference for the fixed request text (text fix 2026-11-16).

Excavation dewatering; a slurry cut-off wall becomes effective at day 20 (TVK changes the K of the 0.8 m wall
cells); four wells pump inside. Outputs: time for the water table at the excavation centre to reach -1.0 m, and the
drawdown at a neighbour's well (150, 0) in layer 2 on day 60.

What the fixed text settles: after the wall closes (day 20) the box drains (the upper sand in about 4 days). The
original reference kept pumping 600 m3/d from a CONFINED layer 2 that could not drain: its head inside the box fell
to -345 m, 325 m below the impermeable base, and that impossible head difference pulled the whole 600 m3/d through
the wall. The fixed text says that the lower sand drains like the upper one (convertible, specific yield 0.20) and
that a well whose water level has fallen to the base of layer 2 delivers only what still flows to it.

How it is built here: Newton formulation (written and checked in the name file), layers 1 and 2 convertible with
Sy 0.20, WEL with AUTO_FLOW_REDUCE (MF6 default fraction 0.1: the rate is cut smoothly once the head in the well
cell is within 10 % of the cell thickness above the cell bottom). Everything else is the original reference.

Run:  python model_fixed.py      (writes ./ws_fixed/ and ./answer_fixed.json next to this file; about 1-2 min)
"""
import json
import os
import time

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
TOP, BOTM = 10.0, [-4.0, -14.0, -20.0]
KH, KV = [20.0, 20.0, 0.01], [4.0, 4.0, 0.001]
SY, SS = 0.20, 1.0e-4
H0 = 8.0
HALF_X, HALF_Y, TW = 20.0, 15.0, 0.8      # excavation half sizes (inside face of wall), wall thickness
K_WALL = 1.0e-6 / 100.0 * 86400.0        # 1e-6 cm/s -> 8.64e-4 m/d
Q_TOTAL = 600.0                          # m3/d, four wells in layer 2
WELLS_XY = [(-10.0, -7.0), (10.0, -7.0), (-10.0, 7.0), (10.0, 7.0)]
NEIGH = (150.0, 0.0)
TARGET = -1.0
T_WALL, T_END = 20.0, 60.0
EXT = 500.0


def axis(half_in, dx=2.0, near=60.0, grow=1.25, dmax=50.0):
    """Cell edges: inner cells to half_in, a TW wall cell, dx cells to `near`, then growth by `grow` up to dmax."""
    e = [0.0]
    n_in = int(round(half_in / dx))
    for _ in range(n_in):
        e.append(e[-1] + half_in / n_in)
    e.append(e[-1] + TW)
    while e[-1] < near - 1e-9:
        e.append(min(e[-1] + dx, near))
    d = dx
    while e[-1] < EXT - 1e-9:
        d = min(d * grow, dmax)
        e.append(min(e[-1] + d, EXT))
    e = np.array(e)
    full = np.concatenate([-e[::-1], e[1:]])
    return np.diff(full), full


def run(ws, dx=2.0, dt_max=0.5, newton=True, cvt2=True, sy2=SY, afr=0.1, dvclose=1e-6):
    """Defaults = the fixed text. Check options: newton=False, cvt2=False, afr=None reproduce the original reference
    (standard formulation, layer 2 confined, pumping never reduced); dx, dt_max, dvclose, sy2, afr for robustness."""
    delr, ex = axis(HALF_X, dx)
    delc, ey = axis(HALF_Y, dx)
    ncol, nrow = len(delr), len(delc)
    xc = 0.5 * (ex[:-1] + ex[1:])
    yc = (0.5 * (ey[:-1] + ey[1:]))[::-1]      # row 0 at the north
    sim = flopy.mf6.MFSimulation(sim_name="hsp06", sim_ws=ws, exe_name=MF6)
    pers = [(T_WALL, int(round(T_WALL / dt_max)), 1.0), (T_END - T_WALL, int(round((T_END - T_WALL) / dt_max)), 1.0)]
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=pers)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True,
                               newtonoptions="NEWTON UNDER_RELAXATION" if newton else None)
    flopy.mf6.ModflowIms(sim, complexity="complex" if newton else "moderate", outer_dvclose=dvclose,
                         inner_dvclose=dvclose * 0.01, outer_maximum=500, inner_maximum=300,
                         linear_acceleration="bicgstab")
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=TOP, botm=BOTM,
                            xorigin=-EXT, yorigin=-EXT)
    lay2 = 1 if cvt2 else 0
    npf = flopy.mf6.ModflowGwfnpf(gwf, k=KH, k33=KV, icelltype=[1, lay2, 0])
    # wall ring cells, all three layers (through both sands into the clay); wall K from the period that starts at day 20
    X, Y = np.meshgrid(xc, yc)
    inner = (np.abs(X) < HALF_X) & (np.abs(Y) < HALF_Y)
    ring = (np.abs(X) < HALF_X + TW) & (np.abs(Y) < HALF_Y + TW) & ~inner
    rc = np.argwhere(ring)
    tvk = [[(k, int(i), int(j)), "K", K_WALL] for k in range(3) for i, j in rc]
    tvk += [[(k, int(i), int(j)), "K33", K_WALL] for k in range(3) for i, j in rc]
    flopy.mf6.ModflowUtltvk(npf, perioddata={1: tvk})
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, lay2, 0], ss=SS, sy=[SY, sy2 if cvt2 else 0.0, 0.0], transient=True)
    bnd = [[(k, i, j), H0] for k in (0, 1) for i in range(nrow) for j in range(ncol)
           if i in (0, nrow - 1) or j in (0, ncol - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=bnd)
    cell = lambda x, y: (int(np.argmin(np.abs(yc - y))), int(np.argmin(np.abs(xc - x))))
    wcells = [(1, *cell(x, y)) for x, y in WELLS_XY]
    welkw = dict(auto_flow_reduce=afr) if afr is not None else {}
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[c, -Q_TOTAL / 4] for c in wcells],
                            observations={"wel.csv": [(f"q{n}", "WEL", c) for n, c in enumerate(wcells)]}, **welkw)
    # centre of the excavation lies on a cell corner (x=0, y=0): average the four surrounding cells
    ic0, jc0 = int(np.searchsorted(-yc, 0.0)) - 1, int(np.searchsorted(xc, 0.0)) - 1
    quad = [(ic0, jc0), (ic0 + 1, jc0), (ic0, jc0 + 1), (ic0 + 1, jc0 + 1)]
    # neighbour well (x=150, y=0, layer 2): y=0 is a row edge and x=150 lies between two column centres ->
    # bilinear interpolation from the four surrounding layer-2 cells
    jn = int(np.searchsorted(xc, NEIGH[0])) - 1
    wx = (NEIGH[0] - xc[jn]) / (xc[jn + 1] - xc[jn])
    neigh = [(1, ic0, jn), (1, ic0 + 1, jn), (1, ic0, jn + 1), (1, ic0 + 1, jn + 1)]
    obs = [(f"c{n}", "head", (0, i, j)) for n, (i, j) in enumerate(quad)]
    obs += [(f"n{n}", "head", c) for n, c in enumerate(neigh)]
    obs += [(f"d{n}", "head", (1, i, j)) for n, (i, j) in enumerate(quad)]        # layer 2 at the centre
    obs += [(f"w{n}", "head", c) for n, c in enumerate(wcells)]                   # well cells
    flopy.mf6.ModflowUtlobs(gwf, digits=15, continuous={"obs.csv": obs})
    flopy.mf6.ModflowGwfoc(gwf)
    sim.write_simulation(silent=True)
    nam = open(os.path.join(ws, "gwf.nam")).read().upper()
    assert ("NEWTON" in nam) == bool(newton), "formulation in the written name file is not the one requested"
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MODFLOW 6 did not end normally"

    o = np.genfromtxt(os.path.join(ws, "obs.csv"), delimiter=",", names=True)
    t = np.concatenate([[0.0], o["time"]])
    hc = np.concatenate([[H0], np.mean([o[f"C{n}"] for n in range(4)], axis=0)])   # water table at the centre
    hn_cells = [o[f"N{n}"] for n in range(4)]
    hn = np.concatenate([[H0], 0.5 * (1 - wx) * (hn_cells[0] + hn_cells[1]) + 0.5 * wx * (hn_cells[2] + hn_cells[3])])
    if hc.min() <= TARGET:
        i = int(np.argmax(hc <= TARGET))
        tt = float(np.interp(-TARGET, -hc[i - 1:i + 1], t[i - 1:i + 1]))           # linear within the time step
    else:
        tt = float("inf")
    ans = {"time_centre_reaches_minus1m_d": tt, "neighbour_drawdown_day60_m": float(H0 - np.interp(T_END, t, hn))}
    w = np.genfromtxt(os.path.join(ws, "wel.csv"), delimiter=",", names=True)
    qtot = -np.sum([w[f"Q{n}"] for n in range(4)], axis=0)
    at = lambda arr, tq: float(np.interp(tq, o["time"], arr))
    h2c = np.mean([o[f"D{n}"] for n in range(4)], axis=0)
    hw = np.min([o[f"W{n}"] for n in range(4)], axis=0)
    info = {"ncell": int(nrow * ncol * 3), "nrow": int(nrow), "ncol": int(ncol),
            "pumped_m3_per_d_day20": at(qtot, 20.0), "pumped_m3_per_d_day25": at(qtot, 25.0),
            "pumped_m3_per_d_day30": at(qtot, 30.0), "pumped_m3_per_d_day60": at(qtot, 60.0),
            "pumped_volume_m3": float(np.sum(qtot * np.diff(t))),
            "layer2_head_centre_day60_m": at(h2c, 60.0), "layer2_head_centre_min_m": float(h2c.min()),
            "well_cell_head_min_m": float(hw.min()), "water_table_centre_day24_m": float(np.interp(24.0, t, hc)),
            "neighbour_drawdown_day20_m": float(H0 - np.interp(20.0, t, hn)),
            "neighbour_drawdown_day30_m": float(H0 - np.interp(30.0, t, hn))}
    return ans, info


if __name__ == "__main__":
    t0 = time.time()
    ans, info = run(os.path.join(HERE, "ws_fixed"))
    info["runtime_s"] = round(time.time() - t0, 1)
    print(json.dumps(ans, indent=1))
    print(json.dumps(info, indent=1))
    with open(os.path.join(HERE, "answer_fixed.json"), "w") as f:
        json.dump(ans, f, indent=1)
