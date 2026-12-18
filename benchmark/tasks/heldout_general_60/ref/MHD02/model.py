"""MHD02 reference: warm effluent in a creek crossing an alluvial aquifer with a supply well
(GWF steady flow with SFR + GWE transient with SFE), 2 years.

Units: m, days, J, degC.  Writes answer.json.
"""
import json
import os
import sys
import tempfile

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "MHD02")

YR = 365.25
NROW, NCOL, D = 25, 40, 50.0
TOP, BOT = 30.0, 0.0
HW, HE = 36.0, 33.0
SROW = 12                       # stream row (0-based), y = 625 m
NREACH = NCOL
SLOPE = 0.0015
RTP0 = 35.0                     # streambed top at the upstream end of reach 1 (x = 0)
RWID, RBTH, RHK, MANN = 6.0, 1.0, 1.0, 0.04
QUP = 0.08 * 86400.0            # 0.08 m3/s at 9 degC into reach 1
TUP = 9.0
QEFF = 0.03 * 86400.0           # 0.03 m3/s cooling effluent at 27 degC into reach 15
TEFF = 27.0
REFF = 14                       # 0-based reach index of reach 15
WELL = (0, 14, 22)              # 100 m south of the stream, x = 1125 m
QW = 6000.0
RCH = 0.250 / YR                # 250 mm/yr at 10 degC
TRCH = 10.0
T0 = 10.0
# GWE properties
POR, RHOS, CPS = 0.28, 2650.0, 800.0
KTS, KTW = 2.8 * 86400.0, 0.58 * 86400.0
KTF_W, RBTHCND = 1.2, 1.0


def run(ws, nstp_per_yr=365, years=5.0, tup=TUP, time_conv=86400.0, ktf_unit=86400.0, rch_ssm=True,
        scheme="TVD", quiet=True):
    os.makedirs(ws, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="mhd02", sim_ws=ws, exe_name=MF6)
    nstp = int(round(years * nstp_per_yr))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(years * YR, nstp, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-6, inner_dvclose=1e-8,
                               outer_maximum=200, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=TOP, botm=BOT)
    xc = (np.arange(NCOL) + 0.5) * D
    yc = NROW * D - (np.arange(NROW) + 0.5) * D
    X, Y = np.meshgrid(xc, yc)
    k = np.full((NROW, NCOL), 15.0)
    k[(X > 1400.0) & (Y < 500.0)] = 4.0          # silty zone in the south-east
    flopy.mf6.ModflowGwfnpf(gwf, k=k, icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=34.5)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, steady_state={0: True})
    chd = [[(0, r, 0), HW, T0] for r in range(NROW)] + [[(0, r, NCOL - 1), HE, T0] for r in range(NROW)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[WELL, -QW, 0.0]], auxiliary=["TEMPERATURE"], pname="WEL")
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH, auxiliary=["TEMPERATURE"], aux={0: [TRCH]}, pname="RCH")
    pkd, con = [], []
    for i in range(NREACH):
        rtp = RTP0 - SLOPE * (i + 0.5) * D
        nc = (1 if i == 0 else 2) if i < NREACH - 1 else 1
        pkd.append([i, (0, SROW, i), D, RWID, SLOPE, rtp, RBTH, RHK, MANN, nc, 1.0, 0])
        c = [i]
        if i > 0:
            c.append(i - 1)
        if i < NREACH - 1:
            c.append(-(i + 1))
        con.append(c)
    perd = [[0, "INFLOW", QUP], [REFF, "INFLOW", QEFF]]
    sfr = flopy.mf6.ModflowGwfsfr(gwf, nreaches=NREACH, packagedata=pkd, connectiondata=con,
                                  perioddata={0: perd}, time_conversion=time_conv, length_conversion=1.0,
                                  save_flows=True, pname="SFR",
                                  stage_filerecord="sfr.stg", budget_filerecord="sfr.cbc")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    imse = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-5, inner_dvclose=1e-7,
                                linear_acceleration="BICGSTAB", filename="gwe.ims")
    sim.register_ims_package(imse, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, nlay=1, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=TOP, botm=BOT)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    flopy.mf6.ModflowGwecnd(gwe, alh=10.0, ath1=1.0, ath2=1.0, ktw=KTW, kts=KTS)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CPS, density_solid=RHOS,
                            heat_capacity_water=4184.0, density_water=1000.0)
    src = [["CHD", "AUX", "TEMPERATURE"], ["WEL", "AUX", "TEMPERATURE"]]
    if rch_ssm:
        src.append(["RCH", "AUX", "TEMPERATURE"])
    flopy.mf6.ModflowGwessm(gwe, sources=src)
    sfe_pkd = [[i, T0, KTF_W * ktf_unit, RBTHCND] for i in range(NREACH)]
    sfe_per = [[0, "INFLOW", tup], [REFF, "INFLOW", TEFF]]
    flopy.mf6.ModflowGwesfe(gwe, flow_package_name="SFR", packagedata=sfe_pkd, reachperioddata={0: sfe_per},
                            temperature_filerecord="sfe.tmp", budget_filerecord="sfe.cbc", save_flows=True,
                            pname="SFE")
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowUtlobs(gwe, continuous={"gwe_obs.csv": [("twell", "TEMPERATURE", WELL)]})
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    sfe_t = flopy.utils.HeadFile(os.path.join(ws, "sfe.tmp"), text="TEMPERATURE").get_data().ravel()
    tw = np.genfromtxt(os.path.join(ws, "gwe_obs.csv"), delimiter=",", names=True)
    stg = flopy.utils.HeadFile(os.path.join(ws, "sfr.stg"), text="STAGE").get_data().ravel()
    sbud = flopy.utils.CellBudgetFile(os.path.join(ws, "sfr.cbc"))
    gwfl = sbud.get_data(text="GWF")[-1]
    ext_out = sbud.get_data(text="EXT-OUTFLOW")[-1]
    res = {"outlet_stream_temp_5yr_C": float(sfe_t[-1]),
           "well_temp_5yr_C": float(tw["TWELL"][-1]),
           "outlet_flow_m3d": float(-ext_out["q"].sum()),
           "net_stream_to_aquifer_m3d": float(-gwfl["q"].sum()),
           "stage_reach15": float(stg[REFF]), "stage_reach1": float(stg[0]),
           "reach_temps": [round(float(v), 3) for v in sfe_t]}
    return res


if __name__ == "__main__":
    r = run(os.path.join(WSROOT, "ws"))
    ans = {"outlet_stream_temp_5yr_C": round(r["outlet_stream_temp_5yr_C"], 3),
           "well_temp_5yr_C": round(r["well_temp_5yr_C"], 3)}
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    json.dump(r, open(os.path.join(HERE, "run_details.json"), "w"), indent=2)
    print(ans)
    print(r)
