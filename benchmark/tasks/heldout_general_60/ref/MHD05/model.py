"""MHD05 reference: single-well thermal push-pull test in a two-layer confined aquifer
(GWF with MAW + GWE with MWE).

Units: m, days, J, degC.  Push: inject 3 L/s of 35 degC water for 5 d; rest 2 d; pull: pump 3 L/s for 7 d.
Prescribed numerics: 1-m cells within 25 m of the well, 30-min time steps, TVD advection.
Writes answer.json.
"""
import json
import os
import sys
import tempfile

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "MHD05")

Q = 3.0e-3 * 86400.0           # 259.2 m3/d (3 L/s)
TINJ, TAMB = 35.0, 12.0
TOP = 0.0
BOTM = [-8.0, -14.0]
KH = [20.0, 60.0]
POR = 0.30
CPS = 850.0                    # solid specific heat, J/kg/K (stated as 0.85 kJ/kg/K)
RHOS = 2650.0
LAM = 2.0                      # bulk thermal conductivity of the saturated aquifer, W/m/K
KTW = 0.6
RW = 0.15
ALPHA_L = 1.5
PHASES = [(5.0, Q), (2.0, 0.0), (7.0, -Q)]


def axis(d=1.0, inner=25.0, f=1.2, outer=300.0):
    n = int(round(inner / d))
    w, s, out = d, inner, []
    while s < outer:
        w = w * f
        out.append(w)
        s += w
    half = out[::-1] + [d] * n
    return np.array(half + [d] + half[::-1])   # odd number of cells; well in the centre cell


def run(ws, d=1.0, steps_per_day=48, inj_rate_temp=True, cps=CPS, quiet=True):
    os.makedirs(ws, exist_ok=True)
    delr = axis(d=d)
    n = len(delr)
    ic = n // 2
    sim = flopy.mf6.MFSimulation(sim_name="mhd05", sim_ws=ws, exe_name=MF6)
    pd = [(dur, int(round(dur * steps_per_day)), 1.0) for dur, _ in PHASES]
    flopy.mf6.ModflowTdis(sim, nper=3, perioddata=pd, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-6, inner_dvclose=1e-8,
                               linear_acceleration="BICGSTAB", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=n, ncol=n, delr=delr, delc=delr, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfnpf(gwf, k=KH, k33=[k / 10 for k in KH], icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1.0e-5, transient={0: True})
    chd = [[(k, r, c), 10.0, TAMB] for k in range(2) for r in range(n) for c in range(n)
           if r in (0, n - 1) or c in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD")
    maw_pkd = [[0, RW, BOTM[-1], 10.0, "THIEM", 2]]
    maw_con = [[0, 0, (0, ic, ic), TOP, BOTM[0], 0.0, 0.0], [0, 1, (1, ic, ic), BOTM[0], BOTM[1], 0.0, 0.0]]
    maw_per = {i: [[0, "RATE", rate]] for i, (_, rate) in enumerate(PHASES)}
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=maw_pkd, connectiondata=maw_con, perioddata=maw_per,
                            save_flows=True, budget_filerecord="maw.cbc", head_filerecord="maw.hds", pname="MAW")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    imse = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-5, inner_dvclose=1e-7,
                                linear_acceleration="BICGSTAB", filename="gwe.ims")
    sim.register_ims_package(imse, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, nlay=2, nrow=n, ncol=n, delr=delr, delc=delr, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGweic(gwe, strt=TAMB)
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    kts = (LAM - POR * KTW) / (1 - POR)
    flopy.mf6.ModflowGwecnd(gwe, alh=ALPHA_L, ath1=ALPHA_L / 10, ath2=ALPHA_L / 10, ktw=KTW * 86400, kts=kts * 86400)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=cps, density_solid=RHOS,
                            heat_capacity_water=4184.0, density_water=1000.0)
    flopy.mf6.ModflowGwessm(gwe, sources=[["CHD", "AUX", "TEMPERATURE"]])
    mwe_per = {0: [[0, "RATE", TINJ]]} if inj_rate_temp else {0: [[0, "TEMPERATURE", TINJ]]}
    mwe = flopy.mf6.ModflowGwemwe(gwe, flow_package_name="MAW", packagedata=[[0, TAMB, 0.0, 0.05]],
                                  mweperioddata=mwe_per, temperature_filerecord="mwe.tmp",
                                  budget_filerecord="mwe.cbc", save_flows=True, pname="MWE")
    mwe.obs.initialize(filename="mwe.obs", continuous={"mwe_obs.csv": [("tw", "temperature", 1)]})
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "ALL")])
    flopy.mf6.ModflowUtlobs(gwe, continuous={"gwe_obs.csv": [("t1", "TEMPERATURE", (0, ic, ic)),
                                                             ("t2", "TEMPERATURE", (1, ic, ic))]})
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    tw = np.genfromtxt(os.path.join(ws, "mwe_obs.csv"), delimiter=",", names=True)
    tc = np.genfromtxt(os.path.join(ws, "gwe_obs.csv"), delimiter=",", names=True)
    t = tw["time"]
    tend_push, tstart_pull = PHASES[0][0], PHASES[0][0] + PHASES[1][0]
    pull = t > tstart_pull + 1e-9
    dt = np.diff(np.concatenate([[t[0] - (t[1] - t[0])], t]))
    e_rec = float(np.sum(Q * dt[pull] * (tw["TW"][pull] - TAMB)))
    e_inj = Q * tend_push * (TINJ - TAMB)
    # flow split between the two connections during pumping (from the MAW budget)
    mb = flopy.utils.CellBudgetFile(os.path.join(ws, "maw.cbc"))
    g = mb.get_data(text="GWF")[-1]
    split = [float(x) for x in g["q"]]
    return {"pumped_temp_end_C": float(tw["TW"][-1]), "heat_recovery_fraction": e_rec / e_inj,
            "cell_temp_layer1_end_C": float(tc["T1"][-1]), "cell_temp_layer2_end_C": float(tc["T2"][-1]),
            "maw_connection_flows_end_m3d": split}


if __name__ == "__main__":
    r = run(os.path.join(WSROOT, "ws"))
    json.dump({"pumped_temp_end_C": round(r["pumped_temp_end_C"], 3),
               "heat_recovery_fraction": round(r["heat_recovery_fraction"], 4)},
              open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    json.dump(r, open(os.path.join(HERE, "run_details.json"), "w"), indent=2)
    print(r)
