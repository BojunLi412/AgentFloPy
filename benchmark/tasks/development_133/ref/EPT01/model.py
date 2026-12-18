"""EPT01 reference: travel time across a two-zone confined strip aquifer (GWF-PRT in one simulation)."""
import json, os, sys
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25


def build_run(ws, dx=5.0, extend=True, perlen=1.0):
    L, width, top, bot = 600.0, 10.0, 20.0, 8.0
    ncol = int(round(L / dx))
    xc = (np.arange(ncol) + 0.5) * dx
    k = np.where(xc < 250.0, 2.5e-4 * 86400.0, 40.0 * 0.3048)  # m/d
    por = np.where(xc < 250.0, 0.30, 0.22)
    sim = flopy.mf6.MFSimulation(sim_name="ept01", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    dis = dict(nlay=1, nrow=1, ncol=ncol, delr=dx, delc=width, top=top, botm=bot)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=k.reshape(1, 1, ncol), icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=46.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 48.0), ((0, 0, ncol - 1), 44.5)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, inner_dvclose=1e-10)
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=por.reshape(1, 1, ncol))
    x0 = 20.0
    j0 = int(x0 // dx) if x0 % dx else int(x0 // dx)
    pts = [(0, (0, 0, j0), x0, width / 2, 14.0)]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=1, packagedata=pts, perioddata={0: ["FIRST"]},
                            exit_solve_tolerance=1e-7, extend_tracking=extend)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv")
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.csv"))
    term = df[df.ireason == 3].iloc[0]
    return {"travel_time_yr": float((term.t - term.trelease) / YR)}, int(term.istatus), float(term.x)


if __name__ == "__main__":
    ans, st, x = build_run(os.path.join(HERE, "ws"))
    print(ans, st, x)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
