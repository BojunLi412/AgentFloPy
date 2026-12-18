"""HPT01 reference: minimum recovery-well pumping rate that captures every particle released over a plume
footprint (unconfined aquifer, two K zones, recharge, river with a silty bed). GWF-PRT in one simulation,
bisection on the rate."""
import json, os, shutil
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25
FT = 0.3048
INCH = 0.0254
P = dict(k_w_ftd=40.0, k_e=25.0, x_zone=1000.0, por=0.22, hw=31.0, stage=25.0, rbot=23.0, bed_kv=0.1,
         bed_t=2.0, rch_in=8.0, xw=910.0, yw=610.0, xd=750.0, yd=470.0, qd_gpm=3.0, top=45.0, bot=5.0)
Lx, Ly, DX = 1800.0, 1200.0, 20.0


def capture(ws, q, stop_weak=True, icelltype=1, river="riv", inch=INCH, ft=FT, count="entered", nx=10, ny=20,
            dx=DX, keep=False, newton=True, **kw):
    p = dict(P, **kw)
    ncol, nrow = int(Lx / dx), int(Ly / dx)
    row = lambda y: int((Ly - y) // dx)
    col = lambda x: int(x // dx)
    cell = lambda x, y: (0, row(y), col(x))
    xc = (np.arange(ncol) + 0.5) * dx
    k = np.where(xc < p["x_zone"], p["k_w_ftd"] * ft, p["k_e"])[None, :] * np.ones((nrow, 1))
    sim = flopy.mf6.MFSimulation(sim_name="hpt01", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON" if newton else None)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=p["top"], botm=p["bot"])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, icelltype=icelltype)
    flopy.mf6.ModflowGwfic(gwf, strt=28.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, i, 0), p["hw"]) for i in range(nrow)])
    if river == "riv":
        cond = p["bed_kv"] * dx * dx / p["bed_t"]
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[((0, i, ncol - 1), p["stage"], cond, p["rbot"]) for i in range(nrow)])
    else:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, i, ncol - 1), p["stage"]) for i in range(nrow)],
                                pname="chd_river", filename="hpt01_river.chd")
    flopy.mf6.ModflowGwfrcha(gwf, recharge=p["rch_in"] * inch / YR)
    wc = cell(p["xw"], p["yw"])
    dc = cell(p["xd"], p["yd"])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(wc, -q), (dc, -p["qd_gpm"] * 0.003785411784 * 1440.0)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-8, inner_dvclose=1e-9,
                               linear_acceleration="BICGSTAB")
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=p["por"])
    xs = 500.0 + 150.0 / nx * (np.arange(nx) + 0.5)
    ys = 450.0 + 300.0 / ny * (np.arange(ny) + 0.5)
    pts = [(n, cell(x, y), x, y, 0.5) for n, (y, x) in enumerate((y, x) for y in ys for x in xs)]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]},
                            local_z=True, exit_solve_tolerance=1e-6, extend_tracking=True,
                            stop_at_weak_sink=stop_weak)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv", track_release=True, track_terminate=True,
                           track_exit=True)
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.csv"))
    wnode = wc[1] * ncol + wc[2] + 1
    term = df[df.ireason == 3].drop_duplicates("irpt", keep="last")
    dnode = dc[1] * ncol + dc[2] + 1
    if count == "entered":
        hit = df[df.icell.isin([wnode, dnode])].irpt.unique()
        frac = len(set(hit)) / len(pts)
    else:
        frac = float((term.icell.isin([wnode, dnode])).mean())
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return frac


def qmin(ws, lo=20.0, hi=3000.0, rtol=0.002, **kw):
    assert capture(ws, hi, **kw) == 1.0, "upper bound does not capture all"
    flo = capture(ws, lo, **kw)
    assert flo < 1.0
    hist = []
    while (hi - lo) / hi > rtol:
        mid = 0.5 * (lo + hi)
        f = capture(ws, mid, **kw)
        hist.append((mid, f))
        if f == 1.0:
            hi = mid
        else:
            lo = mid
    return hi, hist


if __name__ == "__main__":
    q, hist = qmin(os.path.join(HERE, "ws"))
    print(q, hist)
    capture(os.path.join(HERE, "ws"), q, keep=True)
    json.dump({"q_min_m3_per_d": q}, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    json.dump(hist, open(os.path.join(HERE, "bisection_history.json"), "w"), indent=1)
