"""HHD01 corrected reference (independent maintainer, reconciliation of 2026-11-10).

Borehole-heat-exchanger (BHE) field in a flowing confined aquifer: largest seasonal heat extraction per metre of
borehole that keeps every BHE cell >= 2.0 degC through 25 heating seasons, and the lowest BHE-cell temperature
at 40 W/m.  GWF (steady regional flow) + GWE (ESL sinks), one-layer plan model.  Units: m, days, J, degC.

Run:  python model_corrected.py     (in its own folder; about 2 minutes on one core)
Writes answer_corrected.json (the two keys of the task) and run_details_corrected.json next to this script.
All MODFLOW files go to ./ws_corrected/ (next to this script) and are removed at the end (HHD01_KEEP_WS=1 keeps
them).

Same physical model and the same workflow as ref/HHD01/model.py + cases.py.  Four things are changed
(see CORRECTION.txt):
  1. FLOW CLOSURE.  The reference gave the flow model IMS COMPLEXITY SIMPLE only (head closure 1e-3 m, residual
     closure 0.1 m3/d) with a start head of 20 m: the steady flow field was never converged (water-budget error
     0.56 % falling to 0.26 %), and in the heat model the residual of every cell is a heat source or sink (the
     model cooled to 10.72 degC with no load at all).  Here: OUTER_DVCLOSE = INNER_DVCLOSE = 1e-9 m,
     INNER_RCLOSE = 1e-7 m3/d (STRICT).
  2. EDGE CELLS.  The reference merged the remainder of each grid axis into the last cell, which made the west and
     east edge columns 33.6 m wide; the request allows 25 m at most.  Here the remainder stays a cell of its own
     (7.58 m in x, 17.58 m in y), so no cell is wider than 25 m and no cell grows by more than 1.25 outwards.
     This matters because the fixed heads (20.0 and 18.8 m) sit in the centres of the edge columns.
  3. BHE CELLS.  The reference's 2-m zone (x 240-360, y 150-250) has its cell corners on the BHE coordinates, so
     the loads were put in cells centred 1 m west and 1 m north of the BHEs.  Here the 2-m zone is x 239-361,
     y 149-251: it covers the zone of the request and every BHE is the centre of a 2 m x 2 m cell.
  4. TIME STEP.  12 steps per half year are 15.22 d; the request asks for 15 d or less.  Here 13 steps (14.05 d).
The script also writes both keys itself (the reference's model.py wrote one key and a quantity that is not a key).
"""
import json
import math
import os
import shutil
import time

import numpy as np
import flopy

MF6 = os.environ.get("MF6_EXE", "/opt/agentflopy/envs/flopy/bin/mf6")
HERE = os.path.dirname(os.path.abspath(__file__))
WSROOT = os.path.join(HERE, "ws_corrected")

YR = 365.25
B = 30.0                       # aquifer thickness = active BHE length, m
T0 = 11.0                      # undisturbed and inflow temperature, degC
TMIN = 2.0                     # freeze-protection limit, degC
K, GRAD = 1.5e-4 * 86400.0, 0.002     # 1.5e-4 m/s in m/d ; nominal regional gradient (west -> east)
POR = 0.30
CVOL = 2.5e6                   # J/m3/K, water-saturated sand
RHOS = 2650.0                  # kg/m3, grains
LAM = 2.4                      # W/m/K, water-saturated sand
KTW = 0.6                      # W/m/K, water
RHOW, CPW = 1000.0, 4184.0
ALPHA_L, ALPHA_T = 2.0, 0.2
NYEARS = 25
WINTER = 182.625               # heating season (d): extraction; rest of the year: no load
DT_MAX = 15.0                  # d, "time steps of 15 days or less"
NSTP = int(math.ceil(WINTER / DT_MAX - 1e-9))     # 13 steps of 14.048 d per half year
BHE_XY = [(x, y) for y in (196.0, 204.0) for x in (292.0, 300.0, 308.0)]
LX, LY = 600.0, 400.0
D, DMAX, FGROW = 2.0, 25.0, 1.25
# 2-m zone: covers x 240-360, y 150-250 of the request and is centred on the BHEs (cell edges at odd metres)
FINE_X, FINE_Y = (239.0, 361.0), (149.0, 251.0)
Q_FORWARD = 40.0               # W/m, second key


def axis(lo, hi, inner):
    """Cell widths from lo to hi: 2-m cells over 'inner', outside widths grow by 1.25 up to 25 m; the last cell is
    the remainder (never wider than 25 m)."""
    n_in = int(round((inner[1] - inner[0]) / D))

    def grow(length):
        w, out, s = D, [], 0.0
        while s < length - 1e-9:
            w = min(w * FGROW, DMAX)
            if s + w > length:
                w = length - s
            out.append(w)
            s += w
        return out

    return np.array(grow(inner[0] - lo)[::-1] + [D] * n_in + grow(hi - inner[1]))


def run(tag, q_wpm):
    """One 25-year run with every BHE extracting q_wpm watts per metre in the heating seasons."""
    ws = os.path.join(WSROOT, tag)
    os.makedirs(ws, exist_ok=True)
    delr = axis(0.0, LX, FINE_X)
    delc = axis(0.0, LY, FINE_Y)[::-1]
    xc = np.cumsum(delr) - delr / 2
    yc = LY - (np.cumsum(delc) - delc / 2)
    nrow, ncol = len(delc), len(delr)
    assert abs(delr.sum() - LX) < 1e-9 and abs(delc.sum() - LY) < 1e-9
    assert delr.max() <= DMAX + 1e-9 and delc.max() <= DMAX + 1e-9

    def cell(x, y):
        r, c = int(np.argmin(abs(yc - y))), int(np.argmin(abs(xc - x)))
        assert abs(yc[r] - y) < 1e-6 and abs(xc[c] - x) < 1e-6, "BHE is not at a cell centre"
        assert abs(delr[c] - D) < 1e-9 and abs(delc[r] - D) < 1e-9
        return r, c

    sim = flopy.mf6.MFSimulation(sim_name="hhd01", sim_ws=ws, exe_name=MF6)
    pd = []
    for _ in range(NYEARS):
        pd += [(WINTER, NSTP, 1.0), (YR - WINTER, NSTP, 1.0)]
    flopy.mf6.ModflowTdis(sim, nper=len(pd), perioddata=pd, time_units="days")

    # ---- flow: steady, confined, fixed heads 20.0 m (west column) and 18.8 m (east column)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, outer_maximum=500,
                               inner_dvclose=1e-9, inner_maximum=500, rcloserecord=[1e-7, "STRICT"],
                               filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=0.0, botm=-B)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=0, save_specific_discharge=True)
    hw, he = 20.0, 20.0 - GRAD * LX
    flopy.mf6.ModflowGwfic(gwf, strt=hw)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, steady_state={0: True})
    chd = [[(0, r, 0), hw, T0] for r in range(nrow)] + [[(0, r, ncol - 1), he, T0] for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])

    # ---- heat
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    imse = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-6, inner_dvclose=1e-8,
                                linear_acceleration="BICGSTAB", filename="gwe.ims")
    sim.register_ims_package(imse, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, nlay=1, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=0.0, botm=-B)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    kts = (LAM - POR * KTW) / (1 - POR)                        # solids value that gives the bulk 2.4 W/m/K
    flopy.mf6.ModflowGwecnd(gwe, alh=ALPHA_L, ath1=ALPHA_T, ath2=ALPHA_T, ktw=KTW * 86400, kts=kts * 86400)
    cps = (CVOL - POR * RHOW * CPW) / ((1 - POR) * RHOS)      # solids value that gives the bulk 2.5 MJ/m3/K
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=cps, density_solid=RHOS,
                            heat_capacity_water=CPW, density_water=RHOW)
    flopy.mf6.ModflowGwessm(gwe, sources=[["CHD", "AUX", "TEMPERATURE"]])
    bcells = [cell(x, y) for x, y in BHE_XY]
    rate = -q_wpm * B * 86400.0                                # W/m x 30 m x 86,400 s/d = J/d per BHE cell
    esl = {}
    for i in range(NYEARS):
        esl[2 * i] = [[(0, r, c), rate] for r, c in bcells]
        esl[2 * i + 1] = []
    flopy.mf6.ModflowGweesl(gwe, stress_period_data=esl, pname="ESL")
    obs = [(f"b{i}", "TEMPERATURE", (0, r, c)) for i, (r, c) in enumerate(bcells)]
    flopy.mf6.ModflowUtlobs(gwe, continuous={"gwe_obs.csv": obs})
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("mf6 failed in " + ws)

    o = np.genfromtxt(os.path.join(ws, "gwe_obs.csv"), delimiter=",", names=True)
    tb = np.vstack([o[f"B{i}"] for i in range(len(bcells))])
    imin = np.unravel_index(np.argmin(tb), tb.shape)
    # checks of the flow solution: heads against the exact plane between the two fixed-head columns
    hds = flopy.utils.HeadFile(os.path.join(ws, "gwf.hds"))
    plane = hw + (he - hw) * (xc - xc[0]) / (xc[-1] - xc[0])
    herr = max(float(abs(hds.get_data(totim=t)[0] - plane[None, :]).max()) for t in hds.get_times())
    return {"q_W_per_m": q_wpm, "tmin_bhe": float(tb.min()), "tmax_bhe": float(tb.max()),
            "tmin_time_d": float(o["time"][imin[1]]), "tmin_bhe_index": int(imin[0]),
            "winter_end_min_by_year": [float(tb[:, 2 * i * NSTP + NSTP - 1].min()) for i in range(NYEARS)],
            "max_head_error_vs_exact_plane_m": herr, "nrow": nrow, "ncol": ncol, "nstp_per_half_year": NSTP,
            "dt_d": WINTER / NSTP, "edge_column_width_m": float(delr[0]), "max_cell_width_m": float(
                max(delr.max(), delc.max())),
            "gradient_between_fixed_head_columns": float((hw - he) / (xc[-1] - xc[0])),
            "bhe_cell_centres": [(float(xc[c]), float(yc[r])) for r, c in bcells]}


def main():
    t_start = time.time()
    hist = []

    def f(q, tag):
        r = run(tag, q)
        hist.append((q, r["tmin_bhe"]))
        return r["tmin_bhe"] - TMIN, r

    # (b) forward run at 40 W/m
    fa, r40 = f(Q_FORWARD, "q40")
    # (a) largest q with min BHE temperature = 2.0 degC: the heat model is linear in the load, so one step from
    # the 40 W/m run lands on the answer; secant steps follow until |Tmin - 2.0| < 1e-6 degC
    qa = Q_FORWARD
    qb = Q_FORWARD * (T0 - TMIN) / (T0 - r40["tmin_bhe"])
    fb, rb = f(qb, "qstar")
    for _ in range(6):
        if abs(fb) < 1e-6:
            break
        qn = qb - fb * (qb - qa) / (fb - fa)
        qa, fa = qb, fb
        qb, (fb, rb) = qn, f(qn, "qstar")
    # control: no load -> every BHE cell must stay at 11.0 degC (it does not when the flow is not converged)
    _, r0 = f(0.0, "q0")
    hist.pop()
    checks = {
        "check_run_at_qmax_tmin_C": rb["tmin_bhe"],
        "no_load_run_min_max_bhe_C": [r0["tmin_bhe"], r0["tmax_bhe"]],
        "max_head_error_vs_exact_plane_m": max(r40["max_head_error_vs_exact_plane_m"],
                                               rb["max_head_error_vs_exact_plane_m"]),
        "winter_minimum_falls_every_year_at_40Wpm": bool(np.all(np.diff(r40["winter_end_min_by_year"]) < 1e-6)),
    }
    ok = (abs(rb["tmin_bhe"] - TMIN) < 1e-5 and abs(r0["tmin_bhe"] - T0) < 1e-5 and abs(r0["tmax_bhe"] - T0) < 1e-5
          and checks["max_head_error_vs_exact_plane_m"] < 1e-6
          and checks["winter_minimum_falls_every_year_at_40Wpm"])
    answer = {"q_max_W_per_m": qb, "tmin_bhe_at_40Wpm_C": r40["tmin_bhe"]}
    json.dump(answer, open(os.path.join(HERE, "answer_corrected.json"), "w"), indent=2)
    json.dump({"answer": answer, "all_checks_passed": ok, "checks": checks, "history_q_tmin": hist,
               "forward_40Wpm": r40, "check_at_qmax": rb, "no_load": r0,
               "seconds": round(time.time() - t_start, 1)},
              open(os.path.join(HERE, "run_details_corrected.json"), "w"), indent=2)
    if not os.environ.get("HHD01_KEEP_WS"):
        shutil.rmtree(WSROOT, ignore_errors=True)
    print(json.dumps(answer), "checks passed:", ok, f"({time.time() - t_start:.0f} s)")
    if not ok:
        raise SystemExit("a self-check failed: see run_details_corrected.json")


if __name__ == "__main__":
    main()
