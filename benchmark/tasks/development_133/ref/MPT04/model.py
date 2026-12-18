"""MPT04 reference: transient capture of a contaminant transect by a new supply well in an unconfined aquifer.
Steady pre-pumping period, then 10 years of pumping; particles released 1.5 years after pumping starts
(GWF-PRT in one simulation)."""
import json, os
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25
P = dict(k=8.0, sy=0.20, ss=2e-5, por=0.28, hw=22.0, he=18.0, q=900.0, xw=1210.0, yw=750.0, trel_yr=0.5, tpump_yr=6.0, x0=810.0)
Lx, Ly, DX = 2000.0, 1500.0, 20.0


def build_run(ws, nstp=120, tsmult=1.05, iconvert=1, release="later", tt_from="release", dx=DX, npt=121, **kw):
    p = dict(P, **kw)
    ncol, nrow = int(Lx / dx), int(Ly / dx)
    cell = lambda x, y: (0, int((Ly - y) // dx), int(x // dx))
    sim = flopy.mf6.MFSimulation(sim_name="mpt04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (p["tpump_yr"] * YR, nstp, tsmult)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=35.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=p["k"], icelltype=1)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, sy=p["sy"], ss=p["ss"], steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfic(gwf, strt=20.0)
    chd = [((0, i, 0), p["hw"]) for i in range(nrow)] + [((0, i, ncol - 1), p["he"]) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    wc = cell(p["xw"], p["yw"])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [(wc, -p["q"])]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-7, inner_dvclose=1e-8,
                               linear_acceleration="BICGSTAB")
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=p["por"])
    ys = np.linspace(450.0, 1050.0, npt)
    x0 = p["x0"]
    pts = [(n, cell(x0, y), x0, y, 0.5) for n, y in enumerate(ys)]
    t0 = 1.0 + p["trel_yr"] * YR
    kwrel = dict(release_timesrecord=[t0], nreleasetimes=None) if release == "later" else dict(perioddata={0: ["FIRST"]})
    if release == "later":
        prp = flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, nreleasetimes=1,
                                      releasetimes=[(t0,)], local_z=True, exit_solve_tolerance=1e-6,
                                      stop_at_weak_sink=True)
    elif release == "start_pumping":
        prp = flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={1: ["FIRST"]},
                                      local_z=True, exit_solve_tolerance=1e-6, stop_at_weak_sink=True)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv")
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.csv"))
    term = df[df.ireason == 3].drop_duplicates("irpt", keep="last").set_index("irpt")
    node = wc[1] * ncol + wc[2] + 1
    cap = term.icell == node
    t_ref = term.trelease if tt_from == "release" else (1.0 + 0 * term.trelease)  # trap: from start of pumping
    tt = (term.t - t_ref)[cap] / YR
    ans = {"frac_captured": float(cap.mean()), "first_arrival_yr": float(tt.min())}
    info = {"status": {int(a): int(b) for a, b in term.istatus.value_counts().items()},
            "trelease_d": float(term.trelease.iloc[0])}
    return ans, info


if __name__ == "__main__":
    ans, info = build_run(os.path.join(HERE, "ws"))
    print(ans, info)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
