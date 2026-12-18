"""HPT06 reference: sorbing pesticide tracked with PRT retardation factors (RETFACTOR = 1 + rho_b Kd / n per
layer), three annual releases under a field, two-layer aquifer with recharge entering at the water table,
supply well screened in the lower layer. GWF-PRT in one simulation; 3 annual steady periods, tracking
extended beyond the last period (EXTEND_TRACKING)."""
import json, os
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25
TOP, BOTM = 30.0, [15.0, 0.0]
P = dict(k=[18.0, 10.0], kv=[1.8, 1.0], por=[0.32, 0.28], rho_b=[1750.0, 1850.0], kd=[0.12, 0.05], rch_mm=250.0,
         hw=27.0, he=23.0, q=800.0, xw=905.0, yw=405.0)
Lx, Ly, DX = 1500.0, 800.0, 10.0


def build_run(ws, dx=DX, iflowface=True, extend=True, rho_conv=1.0e-3, retard=True, tt_from="release", nside=8, **kw):
    p = dict(P, **kw)
    ncol, nrow, nlay = int(Lx / dx), int(Ly / dx), 2
    row = lambda y: int((Ly - y) // dx)
    col = lambda x: int(x // dx)
    dis = dict(nlay=nlay, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOTM)
    sim = flopy.mf6.MFSimulation(sim_name="hpt06", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=3, perioddata=[(365.0, 1, 1.0)] * 3)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=p["k"], k33=p["kv"], icelltype=[1, 0])
    flopy.mf6.ModflowGwfic(gwf, strt=25.0)
    chd = [((l, i, 0), p["hw"]) for l in range(nlay) for i in range(nrow)]
    chd += [((l, i, ncol - 1), p["he"]) for l in range(nlay) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    r = p["rch_mm"] / 1000.0 / YR
    rspd = [((0, i, j), r) + ((-1,) if iflowface else ()) for i in range(nrow) for j in range(1, ncol - 1)]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rspd, auxiliary=["IFLOWFACE"] if iflowface else None)
    wc = (1, row(p["yw"]), col(p["xw"]))
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(wc, -p["q"])])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-8, inner_dvclose=1e-9,
                               linear_acceleration="BICGSTAB")
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    R = [1.0 + rb * rho_conv * kd / n for rb, kd, n in zip(p["rho_b"], p["kd"], p["por"])] if retard else [1.0, 1.0]
    flopy.mf6.ModflowPrtmip(prt, porosity=p["por"], retfactor=R)
    s = 200.0 / nside
    xs = 300.0 + s / 2 + s * np.arange(nside)
    ys = 300.0 + s / 2 + s * np.arange(nside)
    pts = [(n, (0, row(y), col(x)), x, y, 1.0) for n, (y, x) in enumerate((y, x) for y in ys for x in xs)]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, nreleasetimes=3,
                            releasetimes=[(0.0,), (365.0,), (730.0,)], local_z=True, exit_solve_tolerance=1e-6,
                            extend_tracking=extend, stop_at_weak_sink=True)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv", track_release=False, track_exit=True,
                           track_terminate=True, track_timestep=False)
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.csv"))
    df["pid"] = list(zip(df.irpt, df.trelease))
    wnode = wc[0] * nrow * ncol + wc[1] * ncol + wc[2] + 1
    term = df[df.ireason == 3].drop_duplicates("pid", keep="last").set_index("pid")
    first = df[df.icell == wnode].groupby("pid").t.min()
    t0 = term.trelease.reindex(first.index) if tt_from == "release" else 0.0
    tt = (first - t0) / YR
    ans = {"median_travel_time_yr": float(np.median(tt)) if len(tt) else float("nan"),
           "first_arrival_yr": float(tt.min()) if len(tt) else float("nan")}
    info = {"frac_captured": float(len(first) / len(term)), "R": R, "n": int(len(term)), "status": {int(a): int(b) for a, b in term.istatus.value_counts().items()}}
    return ans, info


if __name__ == "__main__":
    ans, info = build_run(os.path.join(HERE, "ws"))
    print(ans, info)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
