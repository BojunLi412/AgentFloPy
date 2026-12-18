"""HHD04 reference: high-temperature aquifer thermal energy storage (HT-ATES), single well, two annual
cycles.  GWF (MAW, BUY with temperature, VSC Voss) + GWE (MWE), 3-D.

Units: m, days, J, degC.  Cycle: inject 1200 m3/d at 75 degC for 120 d, rest 60 d, extract 1200 m3/d for
120 d, rest 65.25 d.  Answer: cycle-2 thermal recovery efficiency (relative to the native 15 degC) and the
produced-water temperature at the end of the cycle-2 extraction.  Writes answer.json.
"""
import json
import os
import sys
import tempfile

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "HHD04")

TNAT, TINJ = 15.0, 75.0
Q = 1200.0
PHASES = [(120.0, +1), (60.0, 0), (120.0, -1), (65.25, 0)]
NCYC = 2
RHO0 = 999.1                    # kg/m3 at 15 degC
BETA_T = 4.1e-4                 # 1/K volumetric thermal expansion
KH, KV = 15.0, 3.0              # m/d at 15 degC
POR = 0.30
LAM_AQ, LAM_CL = 2.5, 1.6       # W/m/K saturated bulk
CVOL_AQ, CVOL_CL = 2.7e6, 2.9e6  # J/m3/K saturated bulk
POR_CL = 0.45
RHOS = 2650.0
KTW = 0.6
AQ_TOP, AQ_BOT, NAQ = -100.0, -125.0, 10
CAP = [8.0, 2.0]               # caprock layers (top -> bottom), m
BASE = [2.0, 8.0]
RW = 0.2


def voss(t):
    return 2.394e-5 * 10 ** (248.37 / (t + 133.15))


def axis(d=5.0, inner=60.0, f=1.3, outer=500.0):
    n = int(round(inner / d))
    w, s, out = d, inner, []
    while s < outer:
        w *= f
        out.append(w)
        s += w
    half = out[::-1] + [d] * n
    return np.array(half + [d] + half[::-1])


def run(ws, d=5.0, steps_per_day=1, drhodc=-RHO0 * BETA_T, inj_rate=True, tref_vsc=TNAT, cvol_mode="correct",
        use_buy=True, use_vsc=True, quiet=True):
    os.makedirs(ws, exist_ok=True)
    delr = axis(d=d)
    n = len(delr)
    ic = n // 2
    dzs = CAP + [(AQ_TOP - AQ_BOT) / NAQ] * NAQ + BASE
    top = AQ_TOP + sum(CAP)
    botm = top - np.cumsum(dzs)
    nlay = len(dzs)
    iaq = list(range(len(CAP), len(CAP) + NAQ))
    isaq = np.zeros(nlay, bool)
    isaq[iaq] = True

    sim = flopy.mf6.MFSimulation(sim_name="hhd04", sim_ws=ws, exe_name=MF6)
    pd = []
    for _ in range(NCYC):
        for dur, _s in PHASES:
            pd.append((dur, int(round(dur * steps_per_day)), 1.0))
    flopy.mf6.ModflowTdis(sim, nper=len(pd), perioddata=pd, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-5, inner_dvclose=1e-7, outer_maximum=100,
                               linear_acceleration="BICGSTAB", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=n, ncol=n, delr=delr, delc=delr, top=top, botm=botm)
    k = np.where(isaq, KH, 1.0e-4)
    k33 = np.where(isaq, KV, 1.0e-5)
    flopy.mf6.ModflowGwfnpf(gwf, k=list(k), k33=list(k33), icelltype=0, save_specific_discharge=True)
    h0 = 10.0
    flopy.mf6.ModflowGwfic(gwf, strt=h0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1.0e-5, transient={0: True})
    chd = [[(kk, r, c), h0, TNAT] for kk in iaq for r in range(n) for c in range(n)
           if r in (0, n - 1) or c in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD")
    con = [[0, i, (kk, ic, ic), botm[kk - 1] if kk > 0 else top, botm[kk], 0.0, 0.0] for i, kk in enumerate(iaq)]
    per = {}
    ip = 0
    for _ in range(NCYC):
        for dur, s in PHASES:
            per[ip] = [[0, "RATE", s * Q]]
            ip += 1
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=[[0, RW, AQ_BOT, h0, "THIEM", len(con), TNAT]],
                            connectiondata=con, perioddata=per, auxiliary=["TEMPERATURE"], save_flows=True,
                            budget_filerecord="maw.cbc", pname="MAW")
    if use_buy:
        flopy.mf6.ModflowGwfbuy(gwf, denseref=RHO0, nrhospecies=1, packagedata=[(0, drhodc, TNAT, "gwe", "TEMPERATURE")])
    if use_vsc:
        flopy.mf6.ModflowGwfvsc(gwf, viscref=voss(tref_vsc), temperature_species_name="TEMPERATURE",
                                thermal_formulation="NONLINEAR", thermal_a2=10.0, thermal_a3=248.37, thermal_a4=133.15,
                                nviscspecies=1, packagedata=[(0, 0.0, tref_vsc, "gwe", "TEMPERATURE")])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    imse = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-4, inner_dvclose=1e-6,
                                linear_acceleration="BICGSTAB", filename="gwe.ims")
    sim.register_ims_package(imse, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, nlay=nlay, nrow=n, ncol=n, delr=delr, delc=delr, top=top, botm=botm)
    flopy.mf6.ModflowGweic(gwe, strt=TNAT)
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    por = np.where(isaq, POR, POR_CL)
    lam = np.where(isaq, LAM_AQ, LAM_CL)
    kts = (lam - por * KTW) / (1 - por)
    cvol = np.where(isaq, CVOL_AQ, CVOL_CL)
    if cvol_mode == "correct":
        cps = (cvol - por * 1000.0 * 4184.0) / ((1 - por) * RHOS)
    else:
        cps = cvol / RHOS
    flopy.mf6.ModflowGwecnd(gwe, alh=2.0, ath1=0.2, ath2=0.2, atv=0.2, ktw=KTW * 86400, kts=list(kts * 86400))
    flopy.mf6.ModflowGweest(gwe, porosity=list(por), heat_capacity_solid=list(cps), density_solid=RHOS,
                            heat_capacity_water=4184.0, density_water=1000.0)
    flopy.mf6.ModflowGwessm(gwe, sources=[["CHD", "AUX", "TEMPERATURE"]])
    mper = {}
    ip = 0
    for _ in range(NCYC):
        for dur, s in PHASES:
            if s > 0:
                mper[ip] = [[0, "RATE", TINJ]] if inj_rate else [[0, "TEMPERATURE", TINJ]]
            ip += 1
    mwe = flopy.mf6.ModflowGwemwe(gwe, flow_package_name="MAW", flow_package_auxiliary_name="TEMPERATURE",
                                  packagedata=[[0, TNAT, 0.0, 0.05]], mweperioddata=mper,
                                  temperature_filerecord="mwe.tmp", budget_filerecord="mwe.cbc", pname="MWE")
    mwe.obs.initialize(filename="mwe.obs", continuous={"mwe_obs.csv": [("tw", "temperature", 1)]})
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowUtlobs(gwe, continuous={"gwe_obs.csv": [(f"t{kk}", "TEMPERATURE", (kk, ic, ic)) for kk in iaq]})
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    o = np.genfromtxt(os.path.join(ws, "mwe_obs.csv"), delimiter=",", names=True)
    co = np.genfromtxt(os.path.join(ws, "gwe_obs.csv"), delimiter=",", names=True)
    t, tw = o["time"], o["TW"]
    dt = np.diff(np.concatenate([[0.0], t]))
    cyc = sum(p[0] for p in PHASES)
    res = {}
    for c in range(NCYC):
        t0 = c * cyc
        inj = (t > t0 + 1e-9) & (t <= t0 + PHASES[0][0] + 1e-9)
        ext0 = t0 + PHASES[0][0] + PHASES[1][0]
        ext = (t > ext0 + 1e-9) & (t <= ext0 + PHASES[2][0] + 1e-9)
        e_in = float(np.sum(Q * dt[inj] * (TINJ - TNAT)))
        e_out = float(np.sum(Q * dt[ext] * (tw[ext] - TNAT)))
        res[f"eff_cycle{c + 1}"] = e_out / e_in
        res[f"tprod_end_cycle{c + 1}"] = float(tw[ext][-1])
    res["eff_cycle2_ref0C"] = float(np.sum(Q * dt[ext] * tw[ext]) / np.sum(Q * dt[inj] * TINJ))
    # well-column cell temperatures (top and bottom aquifer layers) during the cycle-2 extraction
    for lab, kk in (("top", iaq[0]), ("bottom", iaq[-1])):
        tc = co[f"T{kk}"]
        res[f"eff_cycle2_{lab}cell"] = float(np.sum(Q * dt[ext] * (tc[ext] - TNAT)) / e_in)
        res[f"tprod_end_cycle2_{lab}cell"] = float(tc[ext][-1])
    return res


if __name__ == "__main__":
    r = run(os.path.join(WSROOT, "ws"))
    json.dump({"recovery_efficiency_cycle2": round(r["eff_cycle2"], 4),
               "production_temp_end_cycle2_C": round(r["tprod_end_cycle2"], 3)},
              open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    json.dump(r, open(os.path.join(HERE, "run_details.json"), "w"), indent=2)
    print(r)
