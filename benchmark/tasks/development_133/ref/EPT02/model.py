"""EPT02 reference: travel time in a recharged strip aquifer between a groundwater divide and a river (GWF-PRT)."""
import json, os
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25


def build_run(ws, rch=180.0 / 1000.0 / YR, perlen=100 * YR, extend=False):
    dx, ncol, width = 10.0, 150, 10.0
    sim = flopy.mf6.MFSimulation(sim_name="ept02", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    dis = dict(nlay=1, nrow=1, ncol=ncol, delr=dx, delc=width, top=25.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=8.0, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=20.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, ncol - 1), 20.0)])
    flopy.mf6.ModflowGwfrcha(gwf, recharge=rch)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, inner_dvclose=1e-10)
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.28)
    pts = [(0, (0, 0, 30), 305.0, width / 2, 12.5)]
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
