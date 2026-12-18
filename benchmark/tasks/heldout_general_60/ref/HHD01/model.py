"""HHD01 reference: borehole-heat-exchanger (BHE) field in a flowing aquifer -- maximum seasonal heat
extraction rate (W per m of borehole) that keeps every BHE cell >= 2.0 degC through 25 heating seasons.
GWF (steady regional flow) + GWE (ESL sinks), 2-D plan view of a 30-m confined aquifer.

Units: m, days, J, degC.  GWE is linear in the ESL load, so T_cell(q) = T0 - q * G; the reference solves
for q* from a run at a trial load and confirms it with a run at q*.  Writes answer.json.
"""
import json
import os
import sys
import tempfile

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "HHD01")

YR = 365.25
B = 30.0                       # aquifer (and active BHE) length, m
T0 = 11.0
TMIN = 2.0
K, GRAD = 1.5e-4 * 86400.0, 0.002     # 1.5e-4 m/s ; hydraulic gradient (west -> east)
POR = 0.30
CVOL = 2.5e6                   # J/m3/K, saturated sediment
RHOS = 2650.0
LAM = 2.4                      # W/m/K, saturated sediment
KTW = 0.6
ALPHA_L, ALPHA_T = 2.0, 0.2
NYEARS = 25
WINTER = 182.625               # heating season length (d), extraction; summer: no load
# BHE layout: 2 rows x 3 columns, 8 m spacing, field centre at (300, 200)
BHE_XY = [(300.0 + dx, 200.0 + dy) for dy in (-4.0, 4.0) for dx in (-8.0, 0.0, 8.0)]
MON_XY = (340.0, 200.0)        # monitoring well 40 m down-gradient of the field centre
LX, LY = 600.0, 400.0


def axis(lo, hi, inner, d=2.0, dmax=25.0, f=1.25):
    n_in = int(round((inner[1] - inner[0]) / d))

    def grow(length):
        w, out, s = d, [], 0.0
        while s < length - 1e-9:
            w = min(w * f, dmax)
            if s + w > length:
                w = length - s
            out.append(w)
            s += w
        if len(out) > 1 and out[-1] < 0.5 * out[-2]:
            out[-2] += out[-1]
            out.pop()
        return out

    return np.array(grow(inner[0] - lo)[::-1] + [d] * n_in + grow(hi - inner[1]))


def run(ws, q_wpm=30.0, d=2.0, dt=15.0, chd_ssm=True, kts_from_bulk=True, cvol_mode="correct",
        esl_unit=86400.0 * B, sign=-1.0, quiet=True):
    """q_wpm: extraction per metre of borehole (W/m).  esl_unit: factor W/m -> ESL rate per cell."""
    os.makedirs(ws, exist_ok=True)
    # 2-m cells cover x 240..360, y 150..250 (BHEs and the monitoring well inside), growth outside
    delr = axis(0.0, LX, (240.0, 360.0), d=d)
    delc = axis(0.0, LY, (150.0, 250.0), d=d)[::-1]
    xc = np.cumsum(delr) - delr / 2
    yc = LY - (np.cumsum(delc) - delc / 2)
    nrow, ncol = len(delc), len(delr)

    def cell(x, y):
        r, c = int(np.argmin(abs(yc - y))), int(np.argmin(abs(xc - x)))
        assert abs(yc[r] - y) < d / 2 + 1e-6 and abs(xc[c] - x) < d / 2 + 1e-6
        return r, c

    sim = flopy.mf6.MFSimulation(sim_name="hhd01", sim_ws=ws, exe_name=MF6)
    pd = []
    for _ in range(NYEARS):
        pd += [(WINTER, int(round(WINTER / dt)), 1.0), (YR - WINTER, int(round((YR - WINTER) / dt)), 1.0)]
    flopy.mf6.ModflowTdis(sim, nper=len(pd), perioddata=pd, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=0.0, botm=-B)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=0, save_specific_discharge=True)
    hw, he = 20.0, 20.0 - GRAD * LX
    flopy.mf6.ModflowGwfic(gwf, strt=hw)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, steady_state={0: True})
    chd = [[(0, r, 0), hw, T0] for r in range(nrow)] + [[(0, r, ncol - 1), he, T0] for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])

    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    imse = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-6, inner_dvclose=1e-8,
                                linear_acceleration="BICGSTAB", filename="gwe.ims")
    sim.register_ims_package(imse, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, nlay=1, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=0.0, botm=-B)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    kts = (LAM - POR * KTW) / (1 - POR) if kts_from_bulk else LAM
    flopy.mf6.ModflowGwecnd(gwe, alh=ALPHA_L, ath1=ALPHA_T, ath2=ALPHA_T, ktw=KTW * 86400, kts=kts * 86400)
    if cvol_mode == "correct":
        cps = (CVOL - POR * 1000.0 * 4184.0) / ((1 - POR) * RHOS)
    else:
        cps = CVOL / RHOS
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=cps, density_solid=RHOS,
                            heat_capacity_water=4184.0, density_water=1000.0)
    if chd_ssm:
        flopy.mf6.ModflowGwessm(gwe, sources=[["CHD", "AUX", "TEMPERATURE"]])
    else:   # trap: no SSM entry for the CHD inflow
        flopy.mf6.ModflowGwessm(gwe)
    bcells = [cell(x, y) for x, y in BHE_XY]
    rate = sign * q_wpm * esl_unit
    esl = {}
    for i in range(NYEARS):
        esl[2 * i] = [[(0, r, c), rate] for r, c in bcells]
        esl[2 * i + 1] = []
    flopy.mf6.ModflowGweesl(gwe, stress_period_data=esl, pname="ESL")
    obs = [(f"b{i}", "TEMPERATURE", (0, r, c)) for i, (r, c) in enumerate(bcells)]
    rm, cm = cell(*MON_XY)
    obs.append(("mon", "TEMPERATURE", (0, rm, cm)))
    flopy.mf6.ModflowUtlobs(gwe, continuous={"gwe_obs.csv": obs})
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    o = np.genfromtxt(os.path.join(ws, "gwe_obs.csv"), delimiter=",", names=True)
    tb = np.vstack([o[f"B{i}"] for i in range(len(bcells))])
    tmin = float(tb.min())
    imin = np.unravel_index(np.argmin(tb), tb.shape)
    tend_winter25 = (NYEARS - 1) * YR + WINTER
    imon = int(np.argmin(abs(o["time"] - tend_winter25)))
    return {"tmin_bhe": tmin, "tmin_time_d": float(o["time"][imin[1]]), "tmin_bhe_index": int(imin[0]),
            "t_mon_end_winter25": float(o["MON"][imon]), "nrow": nrow, "ncol": ncol}


def solve(tag, q_trial=30.0, tol=0.002, maxit=8, **kw):
    """Secant iteration on q (W/m) for min BHE temperature = TMIN (TVD makes the response slightly nonlinear)."""
    hist = []

    def f(q):
        r = run(os.path.join(WSROOT, tag), q_wpm=q, **kw)
        hist.append((q, r["tmin_bhe"]))
        return r["tmin_bhe"] - TMIN, r

    f0, r0 = f(q_trial)
    g = (T0 - r0["tmin_bhe"]) / q_trial
    if g <= 0:
        return {"q_max_W_per_m": float("inf"), "t_monitor_end_winter25_C": float("nan"), "history": hist,
                "note": "no cooling: extraction never lowers the BHE temperature"}
    q1 = (T0 - TMIN) / g
    if q1 > 1e4:
        f1, r1 = f(q1)
        return {"q_max_W_per_m": q1, "t_monitor_end_winter25_C": r1["t_mon_end_winter25"], "history": hist,
                "check_at_qstar": r1}
    qa, fa = q_trial, f0
    qb, (fb, rb) = q1, f(q1)
    for _ in range(maxit):
        if abs(fb) < tol:
            break
        qn = qb - fb * (qb - qa) / (fb - fa)
        qa, fa = qb, fb
        qb, (fb, rb) = qn, f(qn)
    return {"q_max_W_per_m": qb, "t_monitor_end_winter25_C": rb["t_mon_end_winter25"], "check_at_qstar": rb,
            "history": hist}


if __name__ == "__main__":
    out = solve("ref")
    json.dump({"q_max_W_per_m": round(out["q_max_W_per_m"], 3),
               "t_monitor_end_winter25_C": round(out["t_monitor_end_winter25_C"], 3)},
              open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    json.dump(out, open(os.path.join(HERE, "run_details.json"), "w"), indent=2)
    print(out)
