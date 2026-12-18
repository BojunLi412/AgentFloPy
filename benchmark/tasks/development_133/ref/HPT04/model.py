"""HPT04 reference: spill particles in a two-aquifer system with an old supply well screened across the
aquitard (MAW, two screens) and a wetland (DRN cells, stop zone). GWF-PRT in one simulation, 3 layers.
Outputs: fraction to the well, fraction to the wetland, median travel time to the well."""
import json, os
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25
GPM = 0.003785411784 * 1440.0
INCH = 0.0254
TOP, BOTM = 32.0, [18.0, 14.0, 0.0]
P = dict(k=[20.0, 0.02, 30.0], kv=[2.0, 0.02, 3.0], por=[0.30, 0.45, 0.25], sy=[0.12, 0.03, 0.10], rch_in=8.0, hw=31.0, he=26.0,
         q_gpm=110.0, xw=1112.5, yw=712.5, wet=(1300.0, 1600.0, 900.0, 1200.0), wet_elev=27.0, leak=0.8)
Lx, Ly, DX = 2000.0, 1500.0, 25.0


def build_run(ws, well="maw", stopzone=True, iflowface=True, gpm=GPM, nside=20, newton=True, wet_bc="drn",
              icell1=1, por_key="por", **kw):
    p = dict(P, **kw)
    ncol, nrow, nlay = int(Lx / DX), int(Ly / DX), 3
    row = lambda y: int((Ly - y) // DX)
    col = lambda x: int(x // DX)
    dis = dict(nlay=nlay, nrow=nrow, ncol=ncol, delr=DX, delc=DX, top=TOP, botm=BOTM)
    sim = flopy.mf6.MFSimulation(sim_name="hpt04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON" if newton else None)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=p["k"], k33=p["kv"], icelltype=[icell1, 0, 0])
    flopy.mf6.ModflowGwfic(gwf, strt=29.0)
    chd = [((l, i, 0), p["hw"]) for l in range(nlay) for i in range(nrow)]
    chd += [((l, i, ncol - 1), p["he"]) for l in range(nlay) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    r = p["rch_in"] * INCH / YR
    rspd = [((0, i, j), r) + ((-1,) if iflowface else ()) for i in range(nrow) for j in range(1, ncol - 1)]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rspd, auxiliary=["IFLOWFACE"] if iflowface else None)
    x0, x1, y0, y1 = p["wet"]
    wet = [(0, i, j) for i in range(nrow) for j in range(ncol)
           if x0 < (j + 0.5) * DX < x1 and y0 < Ly - (i + 0.5) * DX < y1]
    if wet_bc == "drn":
        flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=[(c, p["wet_elev"], p["leak"] * DX * DX) for c in wet])
    else:
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[(c, p["wet_elev"], p["leak"] * DX * DX, p["wet_elev"] - 1.0)
                                                         for c in wet])
    i, j = row(p["yw"]), col(p["xw"])
    q = p["q_gpm"] * gpm
    wcells = [(2, i, j)] if well == "wel_lower_only" else [(0, i, j), (2, i, j)]
    if well == "maw":
        flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=[(0, 0.10, 0.0, 28.0, "THIEM", 2)],
                                connectiondata=[(0, 0, (0, i, j), 24.0, 18.0, 0.0, 0.0),
                                                (0, 1, (2, i, j), 14.0, 0.0, 0.0, 0.0)],
                                perioddata={0: [(0, "RATE", -q)]})
    elif well == "wel_lower_only":
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((2, i, j), -q)])
    elif well == "wel_custom":
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, i, j), -q * p["f_upper"]), ((2, i, j), -q * (1 - p["f_upper"]))])
    elif well == "wel_split_thickness":
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, i, j), -q * 6 / 20), ((2, i, j), -q * 14 / 20)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-8, inner_dvclose=1e-9,
                               linear_acceleration="BICGSTAB")
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    iz = np.zeros((nlay, nrow, ncol), dtype=int)
    for c in wet:
        iz[c] = 1
    flopy.mf6.ModflowPrtmip(prt, porosity=p[por_key], izone=iz)
    s = 200.0 / nside
    xs = 500.0 + s / 2 + s * np.arange(nside)
    ys = 650.0 + s / 2 + s * np.arange(nside)
    pts = [(n, (0, row(y), col(x)), x, y, 1.0) for n, (y, x) in enumerate((y, x) for y in ys for x in xs)]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]},
                            local_z=True, exit_solve_tolerance=1e-6, extend_tracking=True,
                            istopzone=1 if stopzone else 0)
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
    wn = {node(c) for c in wcells}
    zn = {node(c) for c in wet}
    term = df[df.ireason == 3].drop_duplicates("irpt", keep="last").set_index("irpt")
    dest = {}
    tw = {}
    for irpt, g in df.sort_values("t").groupby("irpt"):
        for c, t in zip(g.icell.values, g.t.values):
            if c in wn:
                dest[irpt] = "well"; tw[irpt] = t - g.trelease.values[0]; break
            if c in zn and stopzone:
                dest[irpt] = "wetland"; break
        else:
            last = g.icell.values[-1]
            dest[irpt] = "wetland" if last in zn else "other"
    d = pd.Series(dest)
    ans = {"frac_well": float((d == "well").mean()), "frac_wetland": float((d == "wetland").mean()),
           "median_travel_time_well_yr": float(np.median(list(tw.values())) / YR) if tw else float("nan")}
    info = {"status": {int(a): int(b) for a, b in term.istatus.value_counts().items()}, "nwet": len(wet)}
    return ans, info


if __name__ == "__main__":
    ans, info = build_run(os.path.join(HERE, "ws"))
    print(ans, info)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
