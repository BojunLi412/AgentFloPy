"""MPT06 reference: oblique low-permeability fault (HFB on every cell face crossed by the fault trace) between a
source area and a supply well. Outputs: fraction of source particles captured by the well and their median
travel time (GWF-PRT in one simulation)."""
import json, os
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25
FT = 0.3048
P = dict(k=20.0, por=0.25, hw=25.0, he=22.0, q=650.0, xw=1110.0, yw=470.0,
         fault_k_ftd=0.05, fault_w_m=1.8, f0=(600.0, 0.0), f1=(900.0, 1000.0))
Lx, Ly = 1500.0, 1000.0


def side(x, y, p):
    (x0, y0), (x1, y1) = p["f0"], p["f1"]
    return np.sign((x1 - x0) * (y - y0) - (y1 - y0) * (x - x0))


def build_run(ws, dx=20.0, stop_weak=True, ft=FT, faces="all", nside=10, hfb=True, **kw):
    p = dict(P, **kw)
    ncol, nrow = int(Lx / dx), int(Ly / dx)
    row = lambda y: int((Ly - y) // dx)
    col = lambda x: int(x // dx)
    cell = lambda x, y: (0, row(y), col(x))
    xc = (np.arange(ncol) + 0.5) * dx
    yc = Ly - (np.arange(nrow) + 0.5) * dx
    X, Y = np.meshgrid(xc, yc)
    S = side(X, Y, p)
    sim = flopy.mf6.MFSimulation(sim_name="mpt06", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=15.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=p["k"], icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=23.5)
    chd = [((0, i, 0), p["hw"]) for i in range(nrow)] + [((0, i, ncol - 1), p["he"]) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    hc = (p["fault_k_ftd"] * ft) / p["fault_w_m"]
    pairs = []
    for i in range(nrow):
        for j in range(ncol):
            if j + 1 < ncol and S[i, j] != S[i, j + 1]:
                pairs.append(((0, i, j), (0, i, j + 1)))
            if faces == "all" and i + 1 < nrow and S[i, j] != S[i + 1, j]:
                pairs.append(((0, i, j), (0, i + 1, j)))
    if hfb:
        flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=[(a, b, hc) for a, b in pairs])
    wc = cell(p["xw"], p["yw"])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(wc, -p["q"])])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-10, inner_dvclose=1e-11)
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=p["por"])
    s = 100.0 / nside
    xs = 200.0 + s / 2 + s * np.arange(nside)
    ys = 450.0 + s / 2 + s * np.arange(nside)
    pts = [(n, cell(x, y), x, y, 7.5) for n, (y, x) in enumerate((y, x) for y in ys for x in xs)]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]},
                            exit_solve_tolerance=1e-6, extend_tracking=True, stop_at_weak_sink=stop_weak)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv")
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.csv"))
    wnode = wc[1] * ncol + wc[2] + 1
    term = df[df.ireason == 3].drop_duplicates("irpt", keep="last").set_index("irpt")
    first = df[df.icell == wnode].groupby("irpt").t.min()
    cap = term.index.isin(first.index)
    tt = (first - term.trelease.reindex(first.index)) / YR
    ans = {"median_travel_time_yr": float(np.median(tt)), "first_arrival_yr": float(tt.min())}
    info = {"frac_captured": float(cap.mean()), "status": {int(a): int(b) for a, b in term.istatus.value_counts().items()}, "nhfb": len(pairs)}
    return ans, info


if __name__ == "__main__":
    ans, info = build_run(os.path.join(HERE, "ws"))
    print(ans, info)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
