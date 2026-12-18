"""MPT02 reference: spill particles in a leaky two-aquifer system pumped by a multi-layer MAW well
(GWF-PRT in one simulation, 4 layers)."""
import json, os
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25
FT = 0.3048
P = dict(q=500.0, rch_mm=300.0, k_up=15.0, kv_clay_ftd=0.01, k3=30.0, k4=6.0, por=[0.30, 0.42, 0.25, 0.25],
         hw=29.0, he=24.0, xw=1310.0, yw=610.0, ys0=800.0)
Lx, Ly = 2000.0, 1200.0
TOP, BOTM = 30.0, [18.0, 15.0, 8.0, 0.0]


def build_run(ws, well="maw", iflowface=True, kv_conv=FT, stop_weak=True, nside=20, extend=True,
              count="entered", DX=20.0, newton=True, **kw):
    p = dict(P, **kw)
    ncol, nrow, nlay = int(Lx / DX), int(Ly / DX), 4
    cell = lambda l, x, y: (l, int((Ly - y) // DX), int(x // DX))
    kh = [p["k_up"], p["kv_clay_ftd"] * kv_conv * 1.0, p["k3"], p["k4"]]
    kv = [p["k_up"] / 10.0, p["kv_clay_ftd"] * kv_conv, p["k3"] / 10.0, p["k4"] / 10.0]
    dis = dict(nlay=nlay, nrow=nrow, ncol=ncol, delr=DX, delc=DX, top=TOP, botm=BOTM)
    sim = flopy.mf6.MFSimulation(sim_name="mpt02", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON" if newton else None)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=kh, k33=kv, icelltype=[1, 0, 0, 0])
    flopy.mf6.ModflowGwfic(gwf, strt=26.0)
    chd = [((l, i, 0), p["hw"]) for l in range(nlay) for i in range(nrow)]
    chd += [((l, i, ncol - 1), p["he"]) for l in range(nlay) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    rch = p["rch_mm"] / 1000.0 / YR
    rspd = [((0, i, j), rch) + ((-1,) if iflowface else ()) for i in range(nrow) for j in range(1, ncol - 1)]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rspd, auxiliary=["IFLOWFACE"] if iflowface else None)
    wc3, wc4 = cell(2, p["xw"], p["yw"]), cell(3, p["xw"], p["yw"])
    if well == "maw":
        flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1,
                                packagedata=[(0, 0.15, BOTM[3], 26.0, "THIEM", 2)],
                                connectiondata=[(0, 0, wc3, BOTM[1], BOTM[2], 0.0, 0.0),
                                                (0, 1, wc4, BOTM[2], BOTM[3], 0.0, 0.0)],
                                perioddata={0: [(0, "RATE", -p["q"])]})
    elif well == "wel_equal":
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(wc3, -p["q"] / 2), (wc4, -p["q"] / 2)])
    elif well == "wel_thickness":
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(wc3, -p["q"] * 7 / 15), (wc4, -p["q"] * 8 / 15)])
    elif well == "wel_T":
        t3, t4 = p["k3"] * 7, p["k4"] * 8
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(wc3, -p["q"] * t3 / (t3 + t4)), (wc4, -p["q"] * t4 / (t3 + t4))])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-8, inner_dvclose=1e-9,
                               linear_acceleration="BICGSTAB")
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=p["por"])
    s = 100.0 / nside
    xs = 300.0 + s / 2 + s * np.arange(nside)
    ys = p["ys0"] + s / 2 + s * np.arange(nside)
    pts = [(n, cell(0, x, y), x, y, 1.0) for n, (y, x) in enumerate((y, x) for y in ys for x in xs)]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]},
                            local_z=True, exit_solve_tolerance=1e-6, extend_tracking=extend,
                            stop_at_weak_sink=stop_weak)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv")
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.csv"))
    node = lambda c: c[0] * nrow * ncol + c[1] * ncol + c[2] + 1
    term = df[df.ireason == 3].drop_duplicates("irpt", keep="last").set_index("irpt")
    entered = df.groupby("irpt").icell.apply(lambda s: bool(set(s) & {node(wc3), node(wc4)}))
    if count == "entered":
        cap = entered.reindex(term.index)
    else:  # trap variant: only particles that terminate in a well cell
        cap = term.icell.isin([node(wc3), node(wc4)])
    wdf = df[df.icell.isin([node(wc3), node(wc4)])].groupby("irpt").t.min()
    tt = (wdf - term.trelease.reindex(wdf.index)) / YR
    ans = {"frac_captured": float(cap.mean()),
           "median_travel_time_yr": float(np.median(tt)) if cap.any() else float("nan")}
    info = {"status": {int(a): int(b) for a, b in term.istatus.value_counts().items()},
            "term_layers": {int(a): int(b) for a, b in term.ilay.value_counts().items()}}
    return ans, info


if __name__ == "__main__":
    ans, info = build_run(os.path.join(HERE, "ws"))
    print(ans, info)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
