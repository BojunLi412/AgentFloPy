"""HPK06 reference: open-pit dewatering wells (MAW) pipe part of their discharge (MVR, UPTO) into a sloped,
clay-lined contact-water pond (LAK with a stage-volume-area table); sulfate followed with MWT + MVT + LKT.

trap variants:
  'bedleak_k'      : lakebed leakance set to the liner K (m/d) instead of K/thickness
  'vertical_walls' : no lake table: pond simulated with vertical walls (area = footprint)
  'mvr_upto'       : MVR UPTO 750 m3/d (750 m3/d of each well sent to the pond) instead of EXCESS 750
  'runoff_conc0'   : LKT RUNOFF concentration not set (dump runoff enters the pond at 0 mg/L)
"""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
YR = 365.25
GPM = 5.450992  # m3/d per US gpm


def pond_table(bot=100.0, a=300.0, b=200.0, side=3.0, hmax=20.0, n=201):
    rows = []
    for h in np.linspace(0.0, hmax, n):
        L, W = a + 2 * side * h, b + 2 * side * h
        vol = a * b * h + side * (a + b) * h ** 2 + (4.0 / 3.0) * side ** 2 * h ** 3
        rows.append((bot + h, vol, L * W))
    return rows


def run(ws, trap=None, refine=1, nstp_per_yr=12, nyears=3.0):
    os.makedirs(ws, exist_ok=True)
    d = 25.0 / refine
    Lx = Ly = 2000.0
    ncol, nrow = int(Lx / d), int(Ly / d)
    top, botm = 100.0, [70.0, 20.0]
    xc = (np.arange(ncol) + 0.5) * d
    yc = Ly - (np.arange(nrow) + 0.5) * d
    X, Y = np.meshgrid(xc, yc)
    sim = flopy.mf6.MFSimulation(sim_name="hpk06", sim_ws=ws, exe_name=MF6)
    nstp = int(round(nyears * nstp_per_yr))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(nyears * YR, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="UNDER_RELAXATION")
    imsf = flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-5, inner_dvclose=1e-7,
                                outer_maximum=300, linear_acceleration="BICGSTAB", filename="gwf.ims", pname="imsf")
    sim.register_ims_package(imsf, ["gwf"])
    idom = np.ones((2, nrow, ncol), dtype=int)
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=botm, idomain=idom)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=[15.0, 2.0], k33=[1.5, 0.5])
    flopy.mf6.ModflowGwfic(gwf, strt=88.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0], sy=[0.15, 0.02], ss=[1e-4, 1e-5], transient={0: True})
    edge = (X < d) | (X > Lx - d) | (Y < d) | (Y > Ly - d)
    chd = []
    for k, c in ((0, 450.0), (1, 120.0)):
        for i, j in zip(*np.where(edge)):
            chd.append(((k, i, j), 88.0, c))
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONCENTRATION"], stress_period_data=chd, pname="chd")
    # dewatering wells (cell centres of the 25 m grid) around the pit centre (1000, 1000)
    wells = [(1012.5, 1137.5), (862.5, 937.5), (1137.5, 937.5)]
    pk, cn, spd = [], [], []
    for w, (x, y) in enumerate(wells):
        j = int(np.argmin(np.abs(xc - x)))
        i = int(np.argmin(np.abs(yc - y)))
        pk.append((w, 0.15, 30.0, 88.0, "THIEM", 2))
        cn.append((w, 0, (0, i, j), 85.0, 70.0, 0.0, 0.0))
        cn.append((w, 1, (1, i, j), 70.0, 30.0, 0.0, 0.0))
        spd.append((w, "RATE", -200.0 * GPM))
    flopy.mf6.ModflowGwfmaw(gwf, packagedata=pk, connectiondata=cn, perioddata={0: spd}, mover=True,
                            head_filerecord="gwf.maw.hds", budget_filerecord="gwf.maw.cbc", pname="maw")
    # pond footprint 300 x 200 m: 500<x<800, 1300<y<1500
    pond = np.where((X > 500) & (X < 800) & (Y > 1300) & (Y < 1500))
    leak = 5e-9 * 86400.0 if trap == "bedleak_k" else 5e-9 * 86400.0 / 0.5
    lcon = [(0, n, (0, i, j), "VERTICAL", leak, 100.0, 100.0, 0.0, 0.0) for n, (i, j) in enumerate(zip(*pond))]
    kw = {}
    if trap != "vertical_walls":
        tab = pond_table()
        laktab = flopy.mf6.ModflowUtllaktab(gwf, nrow=len(tab), ncol=3, table=tab, filename="pond.tab", pname="tab")
        kw["tables"] = [(0, "pond.tab")]
    flopy.mf6.ModflowGwflak(gwf, nlakes=1, noutlets=0, ntables=0 if trap == "vertical_walls" else 1,
                            packagedata=[(0, 100.0, len(lcon))], connectiondata=lcon,
                            perioddata={0: [(0, "RAINFALL", 0.30 / YR), (0, "EVAPORATION", 1.50 / YR), (0, "RUNOFF", 120.0)]},
                            mover=True, stage_filerecord="gwf.lak.stg", budget_filerecord="gwf.lak.cbc",
                            pname="lak", **kw)
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=3, maxpackages=2, packages=[("maw",), ("lak",)],
                            perioddata={0: [("maw", w, "lak", 0, "UPTO" if trap == "mvr_upto" else "EXCESS", 750.0) for w in range(3)]},
                            budget_filerecord="gwf.mvr.cbc", pname="mvr")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "ALL")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, complexity="moderate", linear_acceleration="BICGSTAB",
                                outer_dvclose=1e-6, inner_dvclose=1e-8, outer_maximum=100, filename="gwt.ims", pname="imst")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=2, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=botm, idomain=idom)
    flopy.mf6.ModflowGwtic(gwt, strt=[450.0, 120.0])
    flopy.mf6.ModflowGwtmst(gwt, porosity=[0.25, 0.05])
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=10.0, ath1=1.0, atv=0.1)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("chd", "AUX", "CONCENTRATION")])
    if trap != "no_mwt":
        flopy.mf6.ModflowGwtmwt(gwt, flow_package_name="maw", packagedata=[(w, 0.0) for w in range(3)],
                                concentration_filerecord="gwt.mwt.ucn", budget_filerecord="gwt.mwt.cbc", pname="mwt")
    flopy.mf6.ModflowGwtlkt(gwt, flow_package_name="lak", packagedata=[(0, 0.0)],
                            lakeperioddata=None if trap == "runoff_conc0" else {0: [(0, "RUNOFF", 1800.0)]},
                            concentration_filerecord="gwt.lkt.ucn", budget_filerecord="gwt.lkt.cbc", pname="lkt")
    if trap != "no_mvt":
        flopy.mf6.ModflowGwtmvt(gwt, budget_filerecord="gwt.mvt.cbc", pname="mvt")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok or "Normal termination" not in open(os.path.join(ws, "mfsim.lst")).read():
        raise RuntimeError(f"MF6 failed in {ws}")
    stg = flopy.utils.HeadFile(os.path.join(ws, "gwf.lak.stg"), text="STAGE").get_alldata().ravel()
    cl = flopy.utils.HeadFile(os.path.join(ws, "gwt.lkt.ucn"), text="CONCENTRATION").get_alldata().ravel()
    lb = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.lak.cbc"))
    terms = {t.decode().strip(): float(lb.get_data(text=t.decode())[-1]["q"].sum()) for t in lb.get_unique_record_names()}
    out = {"pond_stage_3yr_m": float(stg[-1]), "pond_sulfate_3yr_mg_per_L": float(cl[-1]), "_lak_terms": terms}
    if trap != "no_mwt":
        cw = flopy.utils.HeadFile(os.path.join(ws, "gwt.mwt.ucn"), text="CONCENTRATION").get_alldata()
        out["_well_conc_end"] = [float(x) for x in np.asarray(cw)[-1].ravel()]
    return out


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    res = run(os.path.join(here, "run"))
    print(res)
    json.dump({k: round(v, 4) for k, v in res.items() if not k.startswith("_")},
              open(os.path.join(here, "answer.json"), "w"), indent=1)
