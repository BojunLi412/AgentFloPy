"""HHT05 reference: warm creek (SFR + SFE) discharging through the water mover (MVR + MVE) into a gravel-pit
lake (LAK + LKE, lakebed conduction) that exchanges water and heat with a 2-layer aquifer (GWF-GWE).
Units: m, days, J, degC.

Conversions: creek inflow 25 L/s = 2160 m3/d; lakebed conductivity 1.2 W/m/K x 86400, thickness 50 cm;
streambed conductivity 1.5 W/m/K x 86400, thickness 30 cm; aquifer K 3.5e-4 m/s = 30.24 m/d;
LAK TIME_CONVERSION 86400 (weir outlet; added 2026-10-01, see review/CHANGES.md - before, the default 1.0 = seconds
made the weir 86400x too weak and pushed the stage above land surface).
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

LX, LY, DX = 600.0, 400.0, 10.0
TOP, BOTM = 20.0, [14.0, 0.0]
K_AQ = 3.5e-4 * 86400.0
H_W, H_E = 18.6, 17.8
LAKE_X, LAKE_Y = (250.0, 350.0), (160.0, 240.0)
LAKE_BOT = BOTM[0]
OUT_INV, OUT_WIDTH = 18.30, 4.0
Q_CREEK = 25.0e-3 * 86400.0
T_CREEK, T_GW, T_LAKE0 = 21.0, 10.0, 12.0
KTF_LAK, RB_LAK = 1.2, 0.50
KTF_SFR, RB_SFR = 1.5, 0.30
BEDLEAK = 0.5            # 1/d lakebed leakance
POR, RHOS, CS = 0.28, 2650.0, 850.0
KTS_W, KTW_W = 2.6, 0.6
TEND = 45.0
MW = (385.0, 205.0)              # monitoring well (layer 1)


def run(ws, dt=0.5, mve=True, sfe_inflow=True, ktf_lak=KTF_LAK * 86400.0, rb_lak=RB_LAK, walls=True,
        q_creek=Q_CREEK, scheme="tvd", dx=DX):
    ncol, nrow = int(round(LX / dx)), int(round(LY / dx))
    xc = dx * (np.arange(ncol) + 0.5)
    yc = LY - dx * (np.arange(nrow) + 0.5)
    inx = (xc > LAKE_X[0]) & (xc < LAKE_X[1])
    iny = (yc > LAKE_Y[0]) & (yc < LAKE_Y[1])
    idom = np.ones((2, nrow, ncol), dtype=int)
    idom[0][np.ix_(iny, inx)] = 0
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND, int(round(TEND / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="moderate", inner_dvclose=1e-8,
                               outer_dvclose=1e-7, inner_maximum=1000, outer_maximum=300,
                               linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=2, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOTM, idomain=idom)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=18.3)
    flopy.mf6.ModflowGwfnpf(gwf, k=K_AQ, k33=K_AQ / 10, icelltype=[1, 0])
    chd = [((k, i, 0), H_W, T_GW) for k in range(2) for i in range(nrow)] + \
          [((k, i, ncol - 1), H_E, T_GW) for k in range(2) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=chd, pname="CHD")
    # lake connections
    con = []
    ii, jj = np.where(iny)[0], np.where(inx)[0]
    for i in ii:
        for j in jj:
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                a, b = i + di, j + dj
                if walls and not (iny[a] and inx[b]):
                    con.append((0, len(con), (0, a, b), "HORIZONTAL", BEDLEAK, 0.0, 0.0, dx / 2, dx))
            con.append((0, len(con), (1, i, j), "VERTICAL", BEDLEAK, 0.0, 0.0, 0.0, 0.0))
    # TIME_CONVERSION: LAK outlet (weir) equations use g in m/s2 unless converted; 86400 for a model in days
    flopy.mf6.ModflowGwflak(gwf, pname="LAK", time_conversion=86400.0, nlakes=1, noutlets=1, ntables=0, mover=True,
                            packagedata=[(0, 18.3, len(con))], connectiondata=con,
                            outlets=[(0, 0, -1, "WEIR", OUT_INV, OUT_WIDTH, 0.0, 0.0)],
                            perioddata=[(0, "STATUS", "ACTIVE")], stage_filerecord="gwf.lak.stg",
                            budget_filerecord="gwf.lak.cbc")
    # creek: from west boundary along row of lake centre to the lake's west shore
    ic = int(np.argmin(abs(yc - 205.0)))      # creek along the row centred at y = 205 m (10-m grid)
    js = np.where(xc < LAKE_X[0])[0]
    nre = len(js)
    pkd, sc = [], []
    for n, j in enumerate(js):
        rtp = 18.6 - 0.001 * xc[j]
        c = [n] + ([n - 1] if n > 0 else []) + ([-(n + 1)] if n < nre - 1 else [])
        pkd.append((n, (0, ic, j), dx, 3.0, 0.001, rtp, 0.5, 0.2, 0.035, len(c) - 1, 1.0, 0))
        sc.append(tuple(c))
    flopy.mf6.ModflowGwfsfr(gwf, pname="SFR", nreaches=nre, packagedata=pkd, connectiondata=sc, mover=True,
                            perioddata=[(0, "INFLOW", q_creek)], unit_conversion=86400.0,
                            budget_filerecord="gwf.sfr.cbc")
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=1, maxpackages=2, packages=[("SFR",), ("LAK",)],
                            perioddata={0: [("SFR", nre - 1, "LAK", 0, "FACTOR", 1.0)]},
                            budget_filerecord="gwf.mvr.cbc")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", inner_dvclose=1e-5,
                                outer_dvclose=1e-4, outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T_GW)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CS, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, alh=1.0, ath1=0.1, atv=0.1, ktw=KTW_W * 86400, kts=KTS_W * 86400)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", "TEMP")])
    flopy.mf6.ModflowGwesfe(gwe, flow_package_name="SFR", pname="SFE",
                            packagedata=[(n, T_GW, KTF_SFR * 86400.0, RB_SFR) for n in range(nre)],
                            reachperioddata=[(0, "INFLOW", T_CREEK)] if sfe_inflow else [],
                            temperature_filerecord="gwe.sfe.bin")
    flopy.mf6.ModflowGwelke(gwe, flow_package_name="LAK", pname="LKE", packagedata=[(0, T_LAKE0, ktf_lak, rb_lak)],
                            print_flows=True,
                            temperature_filerecord="gwe.lke.bin", budget_filerecord="gwe.lke.cbc")
    if mve:
        flopy.mf6.ModflowGwemve(gwe, budget_filerecord="gwe.mve.cbc")
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    tl = flopy.utils.HeadFile(os.path.join(ws, "gwe.lke.bin"), text="TEMPERATURE", precision="double")
    tlake = float(tl.get_data(totim=tl.get_times()[-1]).ravel()[0])
    T = gwe.output.temperature().get_data()
    i, j = int(np.argmin(abs(yc - MW[1]))), int(np.argmin(abs(xc - MW[0])))
    return {"lake_temp_45d_C": tlake, "temp_mw_east_layer1_45d_C": float(T[0, i, j])}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)
