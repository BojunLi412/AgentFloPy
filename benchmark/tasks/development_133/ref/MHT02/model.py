"""MHT02 reference: summer-warm stream crossing a cool gaining aquifer reach; SFR + SFE with streambed
conduction (GWF-GWE). Units: m, days, J, degC.

Conversions: 35 L/s = 3024 m3/d; streambed K 2.0e-5 m/s = 1.728 m/d; ktf 1.4 W/m/K x 86400;
streambed conduction thickness 25 cm = 0.25 m; aquifer K 4.0e-4 m/s = 34.56 m/d.
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

LX, LY, DX = 2000.0, 400.0, 20.0
TOP, BOT = 104.0, 80.0
K_AQ = 4.0e-4 * 86400.0
H_SIDE = 101.0
NREACH = 100
RWID, RBTH = 6.0, 0.5
RHK = 2.0e-6 * 86400.0
STAGE_TOP0, SLOPE = 100.6, 0.0005      # streambed top at upstream end, gradient
Q_IN = 35.0e-3 * 86400.0
T_STREAM_IN, T_AQ = 22.0, 9.0
POR, RHOS, CS = 0.28, 2650.0, 880.0
KTS_W, KTW_W = 2.7, 0.6
KTF_W, RBTHCND = 1.4, 0.25
TEND = 20.0


def run(ws, dx=DX, dt=0.25, ktf=KTF_W * 86400.0, rbthcnd=RBTHCND, set_inflow_temp=True, scheme="tvd"):
    ncol, nrow = int(round(LX / dx)), int(round(LY / dx))
    rmid = nrow // 2
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND, int(round(TEND / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="moderate", inner_dvclose=1e-8,
                               outer_dvclose=1e-7, linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=H_SIDE)
    flopy.mf6.ModflowGwfnpf(gwf, k=K_AQ, icelltype=1)
    chd = [((0, 0, j), H_SIDE, T_AQ) for j in range(ncol)] + [((0, nrow - 1, j), H_SIDE, T_AQ) for j in range(ncol)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=chd, pname="CHD")
    # stream: one reach per column, along the middle row, total length LX
    nre = ncol
    rlen = LX / nre
    pkd, con = [], []
    for j in range(nre):
        x = (j + 0.5) * rlen
        rtp = STAGE_TOP0 - SLOPE * x
        ic = [j] + ([-(j + 1)] if j < nre - 1 else [])
        if j > 0:
            ic = [j, j - 1] + ([-(j + 1)] if j < nre - 1 else [])
        pkd.append((j, (0, rmid, j), rlen, RWID, SLOPE, rtp, RBTH, RHK, 0.035, len(ic) - 1, 1.0, 0))
        con.append(tuple(ic))
    flopy.mf6.ModflowGwfsfr(gwf, pname="SFR", nreaches=nre, packagedata=pkd, connectiondata=con,
                            perioddata=[(0, "INFLOW", Q_IN)], unit_conversion=86400.0,
                            budget_filerecord="gwf.sfr.cbc", stage_filerecord="gwf.sfr.stg")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", head_filerecord="gwf.hds",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", inner_dvclose=1e-7,
                                outer_dvclose=1e-6, outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T_AQ)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CS, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, ktw=KTW_W * 86400, kts=KTS_W * 86400)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", "TEMP")])
    sfe_pd = [(j, T_AQ, ktf, rbthcnd) for j in range(nre)]
    per = [(0, "INFLOW", T_STREAM_IN)] if set_inflow_temp else []
    flopy.mf6.ModflowGwesfe(gwe, flow_package_name="SFR", packagedata=sfe_pd, reachperioddata=per,
                            temperature_filerecord="gwe.sfe.bin", budget_filerecord="gwe.sfe.cbc", pname="SFE",
                            save_flows=True)
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", budget_filerecord="gwe.cbc",
                           saverecord=[("TEMPERATURE", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    ts = flopy.utils.HeadFile(os.path.join(ws, "gwe.sfe.bin"), text="TEMPERATURE", precision="double")
    tsfe = ts.get_data(totim=ts.get_times()[-1]).ravel()
    nre_mid = int(round(1000.0 / rlen)) - 1        # reach whose downstream end is at x = 1000 m
    return {"stream_temp_1km_20d_C": float(tsfe[nre_mid]), "stream_temp_outlet_20d_C": float(tsfe[-1])}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)
