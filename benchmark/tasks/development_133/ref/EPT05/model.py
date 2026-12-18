"""EPT05 reference: vertical travel time through a layered aquitard sequence (1-D column, 4 layers, GWF-PRT)."""
import json, os
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25
FT = 0.3048
KV = [0.012 / 100 * 86400, 0.0028 * FT, 0.04, 50.0]  # m/d : sand (cm/s), clay (ft/d), silt (m/d), gravel (m/d)
POR = [0.32, 0.42, 0.38, 0.25]
BOT = [22.0, 19.0, 13.0, 3.0]


def build_run(ws, kv=KV, por=POR, nsub=1):
    # nsub: split each of the two middle units into nsub model layers (verification only)
    tops = [30.0] + BOT[:-1]
    botm, kk, pp, unit = [], [], [], []
    for u in range(4):
        n = nsub if u in (1, 2) else 1
        for s in range(n):
            botm.append(tops[u] - (tops[u] - BOT[u]) * (s + 1) / n); kk.append(kv[u]); pp.append(por[u]); unit.append(u)
    nlay = len(botm)
    sim = flopy.mf6.MFSimulation(sim_name="ept05", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    dis = dict(nlay=nlay, nrow=1, ncol=1, delr=1.0, delc=1.0, top=30.0, botm=botm)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=[k * 10 for k in kk], k33=kk, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=25.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 29.0), ((nlay - 1, 0, 0), 17.0)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-10, inner_dvclose=1e-11)
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=pp)
    pts = [(0, (1, 0, 0), 0.5, 0.5, 22.0)]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=1, packagedata=pts, perioddata={0: ["FIRST"]},
                            exit_solve_tolerance=1e-7, extend_tracking=True)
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
    return {"travel_time_yr": float((term.t - term.trelease) / YR)}, int(term.istatus), float(term.z)


if __name__ == "__main__":
    ans, st, z = build_run(os.path.join(HERE, "ws"))
    print(ans, st, z)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
