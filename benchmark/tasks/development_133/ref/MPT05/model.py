"""MPT05 reference: 2- and 10-year time-of-travel distances upgradient of a supply well by backward tracking:
steady GWF run -> flopy reverse() of head and budget files -> separate PRT simulation (FMI)."""
import json, os
import numpy as np, pandas as pd, flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25
MGD = 3785.411784  # m3/d per million US gallons per day
P = dict(kx=30.0, ky=10.0, por=0.20, hw=30.0, he=26.0, q_mgd=0.35, xw=2010.0, yw=1010.0, top=45.0)
Lx, Ly = 3000.0, 2000.0


def build_run(ws, dx=20.0, icelltype=1, mgd=MGD, kswap=False, nface=10, method="backward", kw_dist=(), **kw):
    p = dict(P, **kw)
    ncol, nrow = int(Lx / dx), int(Ly / dx)
    cell = lambda x, y: (0, int((Ly - y) // dx), int(x // dx))
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=p["top"], botm=0.0)
    fws = os.path.join(ws, "flow")
    s1 = flopy.mf6.MFSimulation(sim_name="flow", sim_ws=fws, exe_name=MF6)
    flopy.mf6.ModflowTdis(s1, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(s1, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    kx, ky = (p["ky"], p["kx"]) if kswap else (p["kx"], p["ky"])
    flopy.mf6.ModflowGwfnpf(gwf, k=kx, k22=ky, icelltype=icelltype, save_specific_discharge=True,
                            save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=28.0)
    chd = [((0, i, 0), p["hw"]) for i in range(nrow)] + [((0, i, ncol - 1), p["he"]) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    wc = cell(p["xw"], p["yw"])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(wc, -p["q_mgd"] * mgd)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    flopy.mf6.ModflowIms(s1, complexity="MODERATE", outer_dvclose=1e-9, inner_dvclose=1e-10,
                         linear_acceleration="BICGSTAB")
    s1.write_simulation(silent=True)
    assert s1.run_simulation(silent=True)[0]
    # well-cell boundary release points (nface per face)
    x0, x1 = wc[2] * dx, (wc[2] + 1) * dx
    y1, y0 = Ly - wc[1] * dx, Ly - (wc[1] + 1) * dx
    f = (np.arange(nface) + 0.5) / nface
    ring = [(x0, y0 + dx * t) for t in f] + [(x1, y0 + dx * t) for t in f] + \
           [(x0 + dx * t, y0) for t in f] + [(x0 + dx * t, y1) for t in f]
    pws = os.path.join(ws, "track")
    s2 = flopy.mf6.MFSimulation(sim_name="track", sim_ws=pws, exe_name=MF6)
    flopy.mf6.ModflowTdis(s2, nper=1, perioddata=[(1.0, 1, 1.0)])
    prt = flopy.mf6.ModflowPrt(s2, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=p["por"])
    if method == "backward":
        flopy.utils.HeadFile(os.path.join(fws, "gwf.hds")).reverse(os.path.join(fws, "gwf_rev.hds"))
        flopy.utils.CellBudgetFile(os.path.join(fws, "gwf.cbc")).reverse(os.path.join(fws, "gwf_rev.cbc"))
        fmi = [("GWFHEAD", "../flow/gwf_rev.hds"), ("GWFBUDGET", "../flow/gwf_rev.cbc")]
        pts = [(n, wc, x, y, 0.5) for n, (x, y) in enumerate(ring)]
        stops = [2 * YR, 10 * YR]
    else:  # forward check: particles on the axis at the given distances upgradient of the well-cell centre
        fmi = [("GWFHEAD", "../flow/gwf.hds"), ("GWFBUDGET", "../flow/gwf.cbc")]
        xwc0 = 0.5 * (x0 + x1)
        pts = [(n, cell(xwc0 - d, 0.5 * (y0 + y1)), xwc0 - d, 0.5 * (y0 + y1), 0.5) for n, d in enumerate(kw_dist)]
        stops = [2 * YR, 10 * YR]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]},
                            local_z=True, exit_solve_tolerance=1e-7, extend_tracking=True,
                            stoptraveltime=10 * YR if method == "backward" else 30 * YR)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv", ntracktimes=2, tracktimes=[(stops[0],), (stops[1],)])
    flopy.mf6.ModflowPrtfmi(prt, packagedata=fmi)
    ems = flopy.mf6.ModflowEms(s2)
    s2.register_solution_package(ems, ["prt"])
    s2.write_simulation(silent=True)
    assert s2.run_simulation(silent=True)[0]
    df = pd.read_csv(os.path.join(pws, "prt.csv"))
    if method != "backward":
        term = df[df.ireason == 3].drop_duplicates("irpt", keep="last").sort_values("irpt")
        return {"arrival_yr": list((term.t - term.trelease) / YR), "status": list(term.istatus)}, {}
    ans = {}
    xwc = 0.5 * (x0 + x1)
    for key, ts in (("tot_distance_2yr_m", stops[0]), ("tot_distance_10yr_m", stops[1])):
        sel = df[np.isclose(df.t, ts)]
        ans[key] = float((xwc - sel.x).max())
    return ans, {"n_at_10yr": int(np.isclose(df.t, stops[1]).sum()), "npart": len(pts)}


if __name__ == "__main__":
    ans, info = build_run(os.path.join(HERE, "ws"))
    print(ans, info)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
