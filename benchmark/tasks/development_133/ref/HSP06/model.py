"""HSP06 reference: excavation dewatering; a slurry cut-off wall becomes effective at day 20 (TVK changes the K of
the 0.8 m wall cells), wells pump inside; time for the head at the excavation centre to reach the target and drawdown
at a neighbour's well."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
TOP, BOTM = 10.0, [-4.0, -14.0, -20.0]
KH, KV = [20.0, 20.0, 0.01], [4.0, 4.0, 0.001]
SY, SS = 0.20, 1.0e-4
H0 = 8.0
HALF_X, HALF_Y, TW = 20.0, 15.0, 0.8      # excavation half sizes (inside face of wall), wall thickness
K_WALL = 1.0e-6 / 100.0 * 86400.0        # 1e-6 cm/s -> m/d
Q_TOTAL = 600.0                          # m3/d, four wells in layer 2
WELLS_XY = [(-10.0, -7.0), (10.0, -7.0), (-10.0, 7.0), (10.0, 7.0)]
NEIGH = (150.0, 0.0)
TARGET = -1.0
T_WALL, T_END = 20.0, 60.0
EXT = 500.0


def axis(half_in, dx=2.0, near=60.0, grow=1.25, dmax=50.0):
    """cell edges from 0 outward (positive side): inner cells to half_in, a TW wall cell, dx cells to `near`, growth."""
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


def run(ws, dx=2.0, dt_max=0.5, k_wall=K_WALL, wall_layers=(0, 1, 2), t_wall=T_WALL, iconvert1=1, wall_period=1,
        steps_per_period=None, wells_xy=WELLS_XY):
    delr, ex = axis(HALF_X, dx)
    delc, ey = axis(HALF_Y, dx)
    ncol, nrow = len(delr), len(delc)
    xc = 0.5 * (ex[:-1] + ex[1:])
    yc = (0.5 * (ey[:-1] + ey[1:]))[::-1]      # row 0 at the north
    sim = flopy.mf6.MFSimulation(sim_name="hsp06", sim_ws=ws, exe_name=MF6)
    pers = [(t_wall, steps_per_period or int(round(t_wall / dt_max)), 1.0),
            (T_END - t_wall, steps_per_period or int(round((T_END - t_wall) / dt_max)), 1.0)]
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=pers)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="")
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         linear_acceleration="bicgstab")
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=TOP, botm=BOTM,
                            xorigin=-EXT, yorigin=-EXT)
    npf = flopy.mf6.ModflowGwfnpf(gwf, k=KH, k33=KV, icelltype=[1, 0, 0])
    # wall ring cells
    X, Y = np.meshgrid(xc, yc)
    inx = (np.abs(X) < HALF_X + TW) & (np.abs(Y) < HALF_Y + TW)
    inner = (np.abs(X) < HALF_X) & (np.abs(Y) < HALF_Y)
    ring = inx & ~inner
    rc = np.argwhere(ring)
    tvk = [[(k, int(i), int(j)), "K", k_wall] for k in wall_layers for i, j in rc]
    tvk += [[(k, int(i), int(j)), "K33", k_wall] for k in wall_layers for i, j in rc]
    flopy.mf6.ModflowUtltvk(npf, perioddata={wall_period: tvk})
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[iconvert1, 0, 0], ss=SS, sy=[SY, 0.0, 0.0], transient=True)
    bnd = [[(k, i, j), H0] for k in (0, 1) for i in range(nrow) for j in range(ncol)
           if i in (0, nrow - 1) or j in (0, ncol - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=bnd)
    def cell(x, y):
        return int(np.argmin(np.abs(yc - y))), int(np.argmin(np.abs(xc - x)))
    wel = [[(1, *cell(x, y)), -Q_TOTAL / 4] for x, y in wells_xy]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel)
    # centre of the excavation lies on a cell edge (x=0, y=0): average the four surrounding layer-1 cells
    ic0, jc0 = int(np.searchsorted(-yc, 0.0)) - 1, int(np.searchsorted(xc, 0.0)) - 1
    centre = [(0, ic0, jc0), (0, ic0 + 1, jc0), (0, ic0, jc0 + 1), (0, ic0 + 1, jc0 + 1)]
    # neighbour well (x=150, y=0, layer 2): y=0 is a row edge and x=150 lies between two column centres ->
    # bilinear interpolation from the four surrounding layer-2 cells
    jn = int(np.searchsorted(xc, NEIGH[0])) - 1
    wx = (NEIGH[0] - xc[jn]) / (xc[jn + 1] - xc[jn])
    neigh = [(1, ic0, jn), (1, ic0 + 1, jn), (1, ic0, jn + 1), (1, ic0 + 1, jn + 1)]
    obs = [(f"c{n}", "head", c) for n, c in enumerate(centre)] + [(f"n{n}", "head", c) for n, c in enumerate(neigh)]
    flopy.mf6.ModflowUtlobs(gwf, continuous={"obs.csv": obs})
    flopy.mf6.ModflowGwfoc(gwf)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    o = np.genfromtxt(os.path.join(ws, "obs.csv"), delimiter=",", names=True)
    t = np.concatenate([[0.0], o["time"]])
    hc = np.concatenate([[H0], np.mean([o[f"C{n}"] for n in range(4)], axis=0)])
    hn_cells = [o[f"N{n}"] for n in range(4)]
    hn = np.concatenate([[H0], 0.5 * (1 - wx) * (hn_cells[0] + hn_cells[1]) + 0.5 * wx * (hn_cells[2] + hn_cells[3])])
    if hc.min() <= TARGET:
        i = int(np.argmax(hc <= TARGET))
        tt = float(np.interp(-TARGET, -hc[i - 1:i + 1], t[i - 1:i + 1]))
    else:
        tt = float("inf")
    return {"time_centre_reaches_minus1m_d": tt, "neighbour_drawdown_day60_m": float(H0 - np.interp(T_END, t, hn)),
            "_ncell": nrow * ncol * 3}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    print(ans)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=1)
