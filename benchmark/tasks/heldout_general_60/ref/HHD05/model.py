"""HHD05 reference: power-plant cooling pond (LAK + LKE) leaking into a two-layer aquifer with a
down-gradient supply well (GWF + GWE), 3 years.

Units: m, days, J, degC.  The pond receives 0.40 m3/s of 33 degC cooling water, evaporates 4.5 mm/d
(LKE removes latent heat), spills over a weir, and seeps into the aquifer.  Writes answer.json.
"""
import json
import os
import sys
import tempfile

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "HHD05")

YR = 365.25
D = 25.0
NCOL, NROW = 60, 40                 # 1500 m x 1000 m
TOP, BOTM = 100.0, [92.0, 60.0]
K1, K33_1, K2, K33_2 = 2.0, 0.2, 20.0, 2.0
HW, HE = 99.0, 96.0
T0 = 12.0
POND_X, POND_Y = (400.0, 800.0), (350.0, 650.0)
BEDLEAK = 0.05                      # 1/d (0.1 m/d silty sand over 2 m)
STAGE0 = 101.9
WEIR_INV, WEIR_W = 101.8, 4.0
QIN = 0.40 * 86400.0
TIN = 33.0
EVAP = 4.5e-3                       # m/d
WELL = (1, 20, 35)                  # layer 2, x = 887.5, y = 487.5
QWELL = 4000.0
# thermal
POR, RHOS, CPS = 0.30, 2650.0, 850.0
KTS, KTW = 2.6, 0.6                 # W/m/K (solids, water)
KTF, RBTHCND = 1.0, 2.0             # lakebed W/m/K, m


def run(ws, years=3.0, steps_per_day=1, tin=TIN, time_conv=86400.0, ktf_unit=86400.0, chd_ssm=True,
        bedleak=BEDLEAK, cps=CPS, quiet=True):
    os.makedirs(ws, exist_ok=True)
    nlay = 2
    xc = (np.arange(NCOL) + 0.5) * D
    yc = NROW * D - (np.arange(NROW) + 0.5) * D
    pond = [(r, c) for r in range(NROW) for c in range(NCOL)
            if POND_X[0] < xc[c] < POND_X[1] and POND_Y[0] < yc[r] < POND_Y[1]]
    sim = flopy.mf6.MFSimulation(sim_name="hhd05", sim_ws=ws, exe_name=MF6)
    nstp = int(round(years * YR * steps_per_day))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(years * YR, nstp, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="UNDER_RELAXATION")
    ims = flopy.mf6.ModflowIms(sim, complexity="COMPLEX", outer_dvclose=1e-5, inner_dvclose=1e-7,
                               outer_maximum=200, linear_acceleration="BICGSTAB", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfnpf(gwf, k=[K1, K2], k33=[K33_1, K33_2], icelltype=[1, 0], save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=97.5)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0], ss=1e-5, sy=[0.15, 0.0], transient={0: True})
    chd = []
    for r in range(NROW):
        for k in range(nlay):
            chd.append([(k, r, 0), HW, T0])
            chd.append([(k, r, NCOL - 1), HE, T0])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[WELL, -QWELL, T0]], auxiliary=["TEMPERATURE"], pname="WEL")
    conn = [[0, i, (0, r, c), "VERTICAL", bedleak, 0.0, 0.0, 0.0, 0.0] for i, (r, c) in enumerate(pond)]
    lak = flopy.mf6.ModflowGwflak(gwf, nlakes=1, noutlets=1, packagedata=[[0, STAGE0, len(conn)]],
                                  connectiondata=conn,
                                  outlets=[[0, 0, -1, "WEIR", WEIR_INV, WEIR_W, 0.0, 0.0]],
                                  perioddata={0: [[0, "INFLOW", QIN], [0, "EVAPORATION", EVAP], [0, "RAINFALL", 0.0]]},
                                  time_conversion=time_conv, length_conversion=1.0, save_flows=True,
                                  stage_filerecord="lak.stg", budget_filerecord="lak.cbc", pname="LAK")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    imse = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-5, inner_dvclose=1e-7,
                                linear_acceleration="BICGSTAB", filename="gwe.ims")
    sim.register_ims_package(imse, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, nlay=nlay, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    flopy.mf6.ModflowGwecnd(gwe, alh=5.0, ath1=0.5, ath2=0.05, ktw=KTW * 86400, kts=KTS * 86400)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=cps, density_solid=RHOS,
                            heat_capacity_water=4184.0, density_water=1000.0, latent_heat_vaporization=2.4535e6)
    src = [["WEL", "AUX", "TEMPERATURE"]]
    if chd_ssm:
        src.append(["CHD", "AUX", "TEMPERATURE"])
    flopy.mf6.ModflowGwessm(gwe, sources=src)
    lke = flopy.mf6.ModflowGwelke(gwe, flow_package_name="LAK", packagedata=[[0, T0, KTF * ktf_unit, RBTHCND]],
                                  lakeperioddata={0: [[0, "EXT-INFLOW", tin], [0, "RAINFALL", 15.0]]},
                                  temperature_filerecord="lke.tmp", budget_filerecord="lke.cbc", save_flows=True,
                                  pname="LKE")
    lke.obs.initialize(filename="lke.obs", continuous={"lke_obs.csv": [("tl", "temperature", 1),
                                                                       ("evap", "evaporation", 1),
                                                                       ("gwe", "lke", 1)]})
    flopy.mf6.ModflowUtlobs(gwe, continuous={"gwe_obs.csv": [("tw", "TEMPERATURE", WELL)]})
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", budget_filerecord="gwe.cbc",
                           saverecord=[("TEMPERATURE", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    lo = np.genfromtxt(os.path.join(ws, "lke_obs.csv"), delimiter=",", names=True)
    go = np.genfromtxt(os.path.join(ws, "gwe_obs.csv"), delimiter=",", names=True)
    stg = flopy.utils.HeadFile(os.path.join(ws, "lak.stg"), text="STAGE").get_data().ravel()[0]
    lb = flopy.utils.CellBudgetFile(os.path.join(ws, "lak.cbc"))
    seep = float(-lb.get_data(text="GWF")[-1]["q"].sum())
    wout = float(-lb.get_data(text="EXT-OUTFLOW")[-1]["q"].sum())
    eb = flopy.utils.CellBudgetFile(os.path.join(ws, "lke.cbc"))
    cond = float(-eb.get_data(text="LAKEBED-COND")[-1]["q"].sum())
    adv = float(-eb.get_data(text="GWF")[-1]["q"].sum())
    return {"pond_temp_3yr_C": float(lo["TL"][-1]), "well_temp_3yr_C": float(go["TW"][-1]),
            "evap_heat_loss_MW": float(-lo["EVAP"][-1] / 86400.0 / 1.0e6),
            "lakebed_conduction_MW": cond / 86400.0 / 1.0e6, "seepage_advective_energy_MW": adv / 86400.0 / 1.0e6,
            "stage_m": float(stg), "seepage_m3d": seep, "weir_outflow_m3d": wout, "npond_cells": len(pond)}


if __name__ == "__main__":
    r = run(os.path.join(WSROOT, "ws"))
    json.dump({"pond_temp_3yr_C": round(r["pond_temp_3yr_C"], 3), "well_temp_3yr_C": round(r["well_temp_3yr_C"], 3),
               "evap_heat_loss_MW": round(r["evap_heat_loss_MW"], 4)},
              open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    json.dump(r, open(os.path.join(HERE, "run_details.json"), "w"), indent=2)
    print(r)
