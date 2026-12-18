"""HPT02 reference: recharge contributing area and median age of water reaching a partially penetrating supply
well in a 4-layer system (GWF-PRT in one simulation). One particle released at the water table in every
top-layer cell; recharge assigned to the top face (IFLOWFACE = -1)."""
import json, os
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25
INCH = 0.0254
FT = 0.3048
TOP = 40.0
BOTM = [24.0, 20.0, 8.0, -10.0]
P = dict(k=[12.0, 0.4, 25.0, 25.0], kv=[1.2, 0.04, 2.5, 2.5], por=[0.30, 0.40, 0.25, 0.25], sy=[0.18, 0.08, 0.15, 0.15], rch_in=10.0,
         q=1200.0, xw=1212.5, yw=1012.5, wlay=2, stage=27.0, rbot=25.5, rcond=400.0)
Lx, Ly = 2500.0, 2000.0


def build_run(ws, dx=25.0, iflowface=True, stop_weak=True, count="entered", icelltype=1, inch=INCH, sub=1,
              por_key="por", **kw):
    p = dict(P, **kw)
    ncol, nrow, nlay = int(Lx / dx), int(Ly / dx), 4
    row = lambda y: int((Ly - y) // dx)
    col = lambda x: int(x // dx)
    dis = dict(nlay=nlay, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOTM)
    sim = flopy.mf6.MFSimulation(sim_name="hpt02", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=p["k"], k33=p["kv"], icelltype=[icelltype, 0, 0, 0])
    flopy.mf6.ModflowGwfic(gwf, strt=30.0)
    rcond = p["rcond"] * dx / 25.0
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[((0, i, ncol - 1), p["stage"], rcond, p["rbot"]) for i in range(nrow)])
    r = p["rch_in"] * inch / YR
    rspd = [((0, i, j), r) + ((-1,) if iflowface else ()) for i in range(nrow) for j in range(ncol)]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rspd, auxiliary=["IFLOWFACE"] if iflowface else None)
    wc = (p["wlay"], row(p["yw"]), col(p["xw"]))
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(wc, -p["q"])])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-8, inner_dvclose=1e-9,
                               linear_acceleration="BICGSTAB")
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=p[por_key])
    pts = []
    f = (np.arange(sub) + 0.5) / sub
    for i in range(nrow):
        for j in range(ncol - 1):  # river column excluded
            for a in f:
                for b in f:
                    pts.append((len(pts), (0, i, j), (j + a) * dx, Ly - (i + b) * dx, 1.0))
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]},
                            local_z=True, exit_solve_tolerance=1e-5, extend_tracking=True,
                            stop_at_weak_sink=stop_weak)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv", track_release=False, track_exit=True,
                           track_terminate=True, track_timestep=False, track_weaksink=True)
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.csv"), usecols=["irpt", "icell", "istatus", "ireason", "t", "trelease"])
    wnode = wc[0] * nrow * ncol + wc[1] * ncol + wc[2] + 1
    if count == "entered":
        hit = df[df.icell == wnode].groupby("irpt").t.min()
    else:
        term = df[df.ireason == 3].drop_duplicates("irpt", keep="last")
        hit = term[term.icell == wnode].set_index("irpt").t
    area_cell = dx * dx / sub ** 2
    tt = (hit - 0.0) / YR
    ans = {"contributing_area_ha": float(len(hit) * area_cell / 1e4), "median_travel_time_yr": float(np.median(tt))}
    info = {"npart": len(pts), "ncap": int(len(hit)), "Q_over_R_ha": p["q"] / r / 1e4}
    return ans, info


if __name__ == "__main__":
    ans, info = build_run(os.path.join(HERE, "ws"))
    print(ans, info)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
