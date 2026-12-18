"""MPT01 reference: capture of particles from a contaminated parcel by a supply well (A), a small
stock well (B) and a river, in an unconfined aquifer with a buried paleochannel.
GWF and PRT in one simulation (GWF-PRT exchange); `fmi=True` runs the alternative two-simulation (FMI) setup."""
import json, os
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25
GPM = 0.003785411784 * 1440.0
INCH = 0.0254

P = dict(qa_gpm=20.0, qb_gpm=8.0, rch_in_yr=9.0, kb=10.0, kc=40.0, por=0.25, west_head=27.0,
         xa=1712.5, ya=812.5, xb=1240.0, yb=762.5, stage=20.0, rbot=18.5, bedk=0.4, bedthk=1.0)
Lx, Ly = 2400.0, 1600.0


def build_run(ws, dx=25.0, stop_weak=True, icelltype=1, gpm=GPM, inch=INCH, nper_side=16, newton=True,
              extend=True, perlen=1.0, fmi=False, **kw):
    p = dict(P, **kw)
    ncol, nrow = int(Lx / dx), int(Ly / dx)
    yc = Ly - (np.arange(nrow) + 0.5) * dx
    k = np.where((yc >= 650) & (yc <= 950), p["kc"], p["kb"])[:, None] * np.ones(ncol)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=50.0, botm=10.0)
    cell = lambda x, y: (0, int((Ly - y) // dx), int(x // dx))
    wa, wb = cell(p["xa"], p["ya"]), cell(p["xb"], p["yb"])

    def add_gwf(sim):
        gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True,
                                   newtonoptions="NEWTON" if newton else None)
        flopy.mf6.ModflowGwfdis(gwf, **dis)
        flopy.mf6.ModflowGwfnpf(gwf, k=k, icelltype=icelltype, save_specific_discharge=True, save_saturation=True)
        flopy.mf6.ModflowGwfic(gwf, strt=25.0)
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, i, 0), p["west_head"]) for i in range(nrow)])
        cond = p["bedk"] * dx * dx / p["bedthk"]
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[((0, i, ncol - 1), p["stage"], cond, p["rbot"])
                                                         for i in range(nrow)])
        flopy.mf6.ModflowGwfrcha(gwf, recharge=p["rch_in_yr"] * inch / YR)
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(wa, -p["qa_gpm"] * gpm), (wb, -p["qb_gpm"] * gpm)])
        flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                               saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
        ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-8, inner_dvclose=1e-9,
                                   linear_acceleration="BICGSTAB")
        sim.register_solution_package(ims, ["gwf"])

    def add_prt(sim, fmi_files=None):
        prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
        flopy.mf6.ModflowPrtdis(prt, **dis)
        flopy.mf6.ModflowPrtmip(prt, porosity=p["por"])
        s = 200.0 / nper_side
        xs = 500.0 + s / 2 + s * np.arange(nper_side)
        ys = 700.0 + s / 2 + s * np.arange(nper_side)
        pts = [(n, cell(x, y), x, y, 1.0) for n, (y, x) in enumerate((y, x) for y in ys for x in xs)]
        flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]},
                                local_z=True, exit_solve_tolerance=1e-6, extend_tracking=extend,
                                stop_at_weak_sink=stop_weak)
        flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv")
        flopy.mf6.ModflowPrtfmi(prt, packagedata=fmi_files)
        ems = flopy.mf6.ModflowEms(sim)
        sim.register_solution_package(ems, ["prt"])

    if not fmi:
        sim = flopy.mf6.MFSimulation(sim_name="mpt01", sim_ws=ws, exe_name=MF6)
        flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)])
        add_gwf(sim)
        add_prt(sim)
        flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
        sim.write_simulation(silent=True)
        ok, _ = sim.run_simulation(silent=True)
        assert ok
        pws = ws
    else:
        s1 = flopy.mf6.MFSimulation(sim_name="flow", sim_ws=os.path.join(ws, "flow"), exe_name=MF6)
        flopy.mf6.ModflowTdis(s1, nper=1, perioddata=[(perlen, 1, 1.0)])
        add_gwf(s1)
        s1.write_simulation(silent=True)
        assert s1.run_simulation(silent=True)[0]
        pws = os.path.join(ws, "track")
        s2 = flopy.mf6.MFSimulation(sim_name="track", sim_ws=pws, exe_name=MF6)
        flopy.mf6.ModflowTdis(s2, nper=1, perioddata=[(perlen, 1, 1.0)])
        add_prt(s2, [("GWFHEAD", "../flow/gwf.hds"), ("GWFBUDGET", "../flow/gwf.cbc")])
        s2.write_simulation(silent=True)
        assert s2.run_simulation(silent=True)[0]
    df = pd.read_csv(os.path.join(pws, "prt.csv"))
    node = lambda c: c[1] * ncol + c[2] + 1
    term = df[df.ireason == 3].drop_duplicates("irpt", keep="last").set_index("irpt")
    inA, inB = term.icell == node(wa), term.icell == node(wb)
    n = len(term)
    tA = (term.t - term.trelease)[inA] / YR
    ans = {"frac_well_A": float(inA.sum() / n), "frac_well_B": float(inB.sum() / n),
           "median_travel_time_A_yr": float(np.median(tA)) if inA.any() else float("nan")}
    info = {"status": {int(a): int(b) for a, b in term.istatus.value_counts().items()}, "n": n,
            "frac_river": float((term.icell % ncol == 0).sum() / n)}
    return ans, info


if __name__ == "__main__":
    ans, info = build_run(os.path.join(HERE, "ws"))
    print(ans, info)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
