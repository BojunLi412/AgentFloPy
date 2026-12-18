"""HHD02 reference: coastal supply well -- time until the pumped water exceeds 250 mg/L chloride.
3-D GWF + GWT (chloride) + BUY, MAW + MWT.  Pre-development equilibrium with the sea is established by a
long spin-up without pumping; then the well pumps 450 m3/d for 30 years.

Units: m, days; concentration = chloride in g/L (= kg/m3).  Writes answer.json.
"""
import json
import os
import sys
import tempfile

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "HHD02")

YR = 365.25
LX, LY, D = 1600.0, 1250.0, 50.0
NCOL, NROW = 32, 25
ZTOP, ZBOT, NLAY = -20.0, -50.0, 10
QIN = 0.30                      # m3/d per m of coastline, fresh, inland face x = 0
CL_SEA, TDS_SEA, RHO_SEA, RHO_F = 19.4, 35.0, 1025.0, 1000.0
K_OUT, B_OUT = 0.5, 5.0         # outcrop band
KH, ANIS = 25.0, 10.0
POR = 0.30
ALH, ATH, ATV_ = 5.0, 0.5, 0.01
DMOL = 1.0e-9 * 86400.0
WELL_XY = (925.0, 625.0)
SCREEN = (-20.0, -32.0)         # top 4 layers
QW = 450.0
CLIM = 0.250                    # g/L chloride
YEARS_PUMP = 30.0


def build(ws, years_spin=600.0, dt_spin=90.0, dt_pump=10.0, years_pump=YEARS_PUMP, drhodc=(RHO_SEA - RHO_F) / CL_SEA,
          csea=CL_SEA, spinup=True, quiet=True):
    os.makedirs(ws, exist_ok=True)
    dz = (ZTOP - ZBOT) / NLAY
    botm = ZTOP - dz * (np.arange(NLAY) + 1)
    xc = (np.arange(NCOL) + 0.5) * D
    yc = LY - (np.arange(NROW) + 0.5) * D
    sim = flopy.mf6.MFSimulation(sim_name="hhd02", sim_ws=ws, exe_name=MF6)
    pd = []
    if spinup:
        pd.append((years_spin * YR, int(round(years_spin * YR / dt_spin)), 1.0))
    pd.append((years_pump * YR, int(round(years_pump * YR / dt_pump)), 1.0))
    flopy.mf6.ModflowTdis(sim, nper=len(pd), perioddata=pd, time_units="days")
    ipump = len(pd) - 1
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-5, inner_dvclose=1e-7,
                               outer_maximum=100, linear_acceleration="BICGSTAB", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=ZTOP, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, k=KH, k33=KH / ANIS, icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=0.5)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfbuy(gwf, denseref=RHO_F, nrhospecies=1,
                            packagedata=[(0, drhodc, 0.0, "gwt", "CONCENTRATION")])
    wel = [[(k, r, 0), QIN * D / NLAY, 0.0] for k in range(NLAY) for r in range(NROW)]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, auxiliary=["CONCENTRATION"], pname="WEL")
    ghb = [[(k, r, NCOL - 1), 0.0, K_OUT * dz * D / B_OUT, csea] for k in range(NLAY) for r in range(NROW)]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, auxiliary=["CONCENTRATION"], pname="GHB")
    rw = int(np.argmin(abs(yc - WELL_XY[1])))
    cw = int(np.argmin(abs(xc - WELL_XY[0])))
    scr = [k for k in range(NLAY) if botm[k] >= SCREEN[1] - 1e-9]
    con = [[0, i, (k, rw, cw), ZTOP if k == 0 else botm[k - 1], botm[k], 0.0, 0.0] for i, k in enumerate(scr)]
    per = {i: [[0, "RATE", 0.0]] for i in range(ipump)}
    per[ipump] = [[0, "RATE", -QW]]
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=[[0, 0.15, botm[scr[-1]], 0.5, "THIEM", len(con), 0.0]],
                            connectiondata=con, perioddata=per, auxiliary=["CONCENTRATION"],
                            save_flows=True, budget_filerecord="maw.cbc", pname="MAW")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-6, inner_dvclose=1e-8,
                                linear_acceleration="BICGSTAB", filename="gwt.ims")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=ZTOP, botm=botm)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=ALH, alv=ALH, ath1=ATH, ath2=ATV_, atv=ATH, diffc=DMOL)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    flopy.mf6.ModflowGwtssm(gwt, sources=[["WEL", "AUX", "CONCENTRATION"], ["GHB", "AUX", "CONCENTRATION"]])
    mwt = flopy.mf6.ModflowGwtmwt(gwt, flow_package_name="MAW", flow_package_auxiliary_name="CONCENTRATION",
                                  packagedata=[[0, 0.0]], concentration_filerecord="mwt.ucn",
                                  budget_filerecord="mwt.cbc", pname="MWT")
    mwt.obs.initialize(filename="mwt.obs", continuous={"mwt_obs.csv": [("cw", "concentration", 1)]})
    flopy.mf6.ModflowUtlobs(gwt, continuous={"gwt_obs.csv": [(f"c{k}", "CONCENTRATION", (k, rw, cw)) for k in scr]})
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    mo = np.genfromtxt(os.path.join(ws, "mwt_obs.csv"), delimiter=",", names=True)
    co = np.genfromtxt(os.path.join(ws, "gwt_obs.csv"), delimiter=",", names=True)
    t0 = years_spin * YR if spinup else 0.0
    return {"t": mo["time"] - t0, "cw": mo["CW"], "cells": {k: co[f"C{k}"] for k in scr}, "scr": scr,
            "c_final": gwt.output.concentration().get_data()}


def crossing(t, c, lim):
    m = t > 0
    t, c = t[m], c[m]
    i = np.where(c >= lim)[0]
    if len(i) == 0:
        return float("nan")
    i = i[0]
    if i == 0:
        return float(t[0])
    return float(t[i - 1] + (lim - c[i - 1]) * (t[i] - t[i - 1]) / (c[i] - c[i - 1]))


def summarize(r, lim=CLIM, conv=1.0):
    t = r["t"]
    cw = r["cw"] * conv
    out = {"time_to_250mgL_Cl_yr": crossing(t, cw, lim) / YR,
           "pumped_Cl_20yr_mg_per_L": float(np.interp(20.0 * YR, t, cw)) * 1000.0}
    for k, c in r["cells"].items():
        out[f"cell_layer{k + 1}_time_yr"] = crossing(t, c * conv, lim) / YR
    # pre-development toe (bottom layer, 50% isochlor) along the well row
    cf = r["c_final"]
    return out


if __name__ == "__main__":
    r = build(os.path.join(WSROOT, "ws"))
    s = summarize(r)
    json.dump({"time_to_250mgL_Cl_yr": round(s["time_to_250mgL_Cl_yr"], 3),
               "pumped_Cl_20yr_mg_per_L": round(s["pumped_Cl_20yr_mg_per_L"], 1)},
              open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    json.dump(s, open(os.path.join(HERE, "run_details.json"), "w"), indent=2)
    print(s)
