"""MPK08 reference: chloride evapo-concentration in a closed-basin lake (GWF LAK + GWT LKT, steady flow, 30-yr transport)."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
YR = 365.25
CFS = 0.3048 ** 3 * 86400.0
P = dict(nrow=20, ncol=30, cell=100.0, top=50.0, b1=40.0, b2=0.0, k1=15.0, k2=25.0,
         hw=49.0, he=46.0, rch_mm_yr=150.0, rain_mm_yr=480.0, evap_mm_yr=1300.0, bedleak=0.02,
         qin_cfs=0.25, c_aq=25.0, c_west=120.0, c_in=18.0, c_lake0=60.0, por=0.30, al=20.0, at=2.0,
         rows=(8, 13), cols=(5, 12), years=30, dt=10.0)
# bathymetry: stage (m), surface area (m2) -- volume integrated with the trapezoid rule
BATHY = [(40.0, 0.15e6), (41.0, 0.22e6), (42.0, 0.28e6), (43.0, 0.33e6), (44.0, 0.37e6), (45.0, 0.40e6),
         (46.0, 0.43e6), (47.0, 0.45e6), (48.0, 0.47e6), (50.0, 0.48e6)]


def table():
    rows, v = [], 0.0
    for n, (s, a) in enumerate(BATHY):
        if n:
            v += 0.5 * (a + BATHY[n - 1][1]) * (s - BATHY[n - 1][0])
        rows.append((s, v, a))
    return rows


def run(ws, trap=None, dt=None, scheme="TVD"):
    dt = dt or P["dt"]
    os.makedirs(ws, exist_ok=True)
    nrow, ncol, cell = P["nrow"], P["ncol"], P["cell"]
    lake = np.zeros((nrow, ncol), bool)
    lake[P["rows"][0] - 1:P["rows"][1], P["cols"][0] - 1:P["cols"][1]] = True
    tlen = P["years"] * YR
    nstp = int(round(tlen / dt))
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(tlen, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="flow", save_flows=True, newtonoptions="UNDER_RELAXATION")
    ims_f = flopy.mf6.ModflowIms(sim, complexity="complex", outer_maximum=400, linear_acceleration="BICGSTAB", outer_dvclose=1e-6, inner_dvclose=1e-8, filename="flow.ims")
    sim.register_ims_package(ims_f, ["flow"])
    idm = np.ones((2, nrow, ncol), int)
    idm[0][lake] = 0
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=nrow, ncol=ncol, delr=cell, delc=cell, top=P["top"],
                            botm=[P["b1"], P["b2"]], idomain=idm)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=[P["k1"], P["k2"]], save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=45.0)
    flopy.mf6.ModflowGwfsto(gwf, steady_state={0: True})
    chd = []
    for lay in range(2):
        for i in range(nrow):
            chd.append(((lay, i, 0), P["hw"], P["c_west"]))
            chd.append(((lay, i, ncol - 1), P["he"], P["c_aq"]))
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    flopy.mf6.ModflowGwfrcha(gwf, recharge=P["rch_mm_yr"] / 1000 / YR, pname="RCH-1")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="flow.hds", budget_filerecord="flow.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    conn = []
    for i in range(nrow):
        for j in range(ncol):
            if not lake[i, j]:
                continue
            conn.append((0, len(conn), (1, i, j), "VERTICAL", P["bedleak"], 0.0, 0.0, 0.0, 0.0))
            for di, dj in [(-1, 0), (1, 0), (0, -1), (0, 1)]:
                if not lake[i + di, j + dj]:
                    conn.append((0, len(conn), (0, i + di, j + dj), "HORIZONTAL", P["bedleak"], P["b1"], P["top"], cell / 2, cell))
    lakkw = {}
    if trap != "no_bathymetry_table":
        lakkw = dict(ntables=1, tables=[(0, "lake.tab")])
    lak = flopy.mf6.ModflowGwflak(
        gwf, pname="LAK-1", nlakes=1, packagedata=[(0, 45.0, len(conn))], connectiondata=conn,
        stage_filerecord="flow.lak.stg", budget_filerecord="flow.lak.cbc", save_flows=True,
        perioddata=[(0, "RAINFALL", P["rain_mm_yr"] / 1000 / YR), (0, "EVAPORATION", P["evap_mm_yr"] / 1000 / YR),
                    (0, "INFLOW", P["qin_cfs"] * CFS)], **lakkw)
    if trap != "no_bathymetry_table":
        tab = table()
        flopy.mf6.ModflowUtllaktab(gwf, nrow=len(tab), ncol=3, table=tab, filename="lake.tab", pname="tab")

    # ---- transport
    gwt = flopy.mf6.ModflowGwt(sim, modelname="cl", save_flows=True)
    ims_t = flopy.mf6.ModflowIms(sim, complexity="moderate", linear_acceleration="BICGSTAB",
                                 outer_dvclose=1e-8, inner_dvclose=1e-9, filename="cl.ims")
    sim.register_ims_package(ims_t, ["cl"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=2, nrow=nrow, ncol=ncol, delr=cell, delc=cell, top=P["top"],
                            botm=[P["b1"], P["b2"]], idomain=idm)
    flopy.mf6.ModflowGwtmst(gwt, porosity=P["por"])
    flopy.mf6.ModflowGwtic(gwt, strt=P["c_aq"])
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=P["al"], ath1=P["at"], atv=P["at"])
    sources = [] if trap == "no_chd_ssm" else [("CHD-1", "AUX", "CONCENTRATION")]
    flopy.mf6.ModflowGwtssm(gwt, **({"sources": sources} if sources else {}))
    lktper = [(0, "RAINFALL", 0.0), (0, "EVAPORATION", 0.0)]
    if trap != "no_inflow_conc":
        lktper.append((0, "EXT-INFLOW", P["c_in"]))
    flopy.mf6.ModflowGwtlkt(gwt, flow_package_name="LAK-1", packagedata=[(0, P["c_lake0"])],
                            lakeperioddata=lktper, concentration_filerecord="cl.lkt.ucn",
                            budget_filerecord="cl.lkt.cbc", pname="LKT-1")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="cl.ucn", budget_filerecord="cl.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="flow", exgmnameb="cl")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("MF6 failed " + ws)
    cf = flopy.utils.HeadFile(os.path.join(ws, "cl.lkt.ucn"), text="CONCENTRATION")
    times = np.array(cf.get_times())
    c = np.array([cf.get_data(totim=t).ravel()[0] for t in times])
    stage = float(flopy.utils.HeadFile(os.path.join(ws, "flow.lak.stg"), text="STAGE").get_data().ravel()[0])

    def at(y):
        return float(np.interp(y * YR, times, c))
    lb = flopy.utils.CellBudgetFile(os.path.join(ws, "flow.lak.cbc"))
    bud = {}
    for t in ["GWF", "RAINFALL", "EVAPORATION", "INFLOW"]:
        q = lb.get_data(text=t)[-1]["q"]
        bud[t] = (float(q[q > 0].sum()), float(q[q < 0].sum()))
    return {"lake_cl_10yr_mg_per_L": at(10), "lake_cl_30yr_mg_per_L": at(30), "_stage": stage, "_bud": bud}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)
