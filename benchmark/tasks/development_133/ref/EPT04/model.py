"""EPT04 reference: capture fraction of a well in uniform regional flow (GWF-PRT, one simulation)."""
import json, os
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
GPM = 0.003785411784 * 1440.0  # m3/d per US gpm
FT = 0.3048


def build_run(ws, dx=20.0, q_m3d=-82.5 * GPM, k=82.0 * FT, perlen=100 * 365.25, extend=False, npart=200):
    Lx = Ly = 3000.0
    ncol, nrow = int(Lx / dx), int(Ly / dx)
    sim = flopy.mf6.MFSimulation(sim_name="ept04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=15.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=27.0)
    chd = [((0, i, 0), 30.0) for i in range(nrow)] + [((0, i, ncol - 1), 24.0) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    xw, yw = 1510.0, 1510.0
    iw, jw = int((Ly - yw) // dx), int(xw // dx)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, iw, jw), q_m3d)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, inner_dvclose=1e-10)
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.25)
    ys = 1012.5 + 1000.0 / npart * np.arange(npart) if npart == 200 else np.linspace(1010, 2010, npart + 2)[1:-1]
    x0 = 510.0
    pts = [(k_, (0, int((Ly - y) // dx), int(x0 // dx)), x0, y, 7.5) for k_, y in enumerate(ys)]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]},
                            exit_solve_tolerance=1e-6, extend_tracking=extend)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv", track_terminate=True)
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.csv"))
    term = df[df.ireason == 3].drop_duplicates("irpt", keep="last")
    wnode = iw * ncol + jw + 1
    cap = term.icell == wnode
    return {"capture_fraction": float(cap.mean())}, {"tmax_captured_yr": float(term[cap].t.max() / 365.25),
                                                     "status": term.istatus.value_counts().to_dict()}


if __name__ == "__main__":
    ans, info = build_run(os.path.join(HERE, "ws"))
    print(ans, info)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
