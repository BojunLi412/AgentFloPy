"""HFL02 reference for the fixed request text (text fix 2026-11-16).

Back-calculation of the hydraulic conductivity of a fault gouge (HFB) from the drawdown observed across the fault
at the end of a 2-day pumping test (confined, regional gradient, prescribed 20 m grid).

The fixed text keeps the criterion "time steps fine enough that the computed drawdown is converged to about 1 mm"
and replaces the example that did not meet it (30 steps x 1.2: 12 mm short) by one that does (200 equal steps of
0.01 d: 0.6 mm short). The key is the TIME-CONVERGED gouge K. It is computed here from equal-step runs with
Richardson extrapolation of the drawdown (backward Euler is first order in the step, so
s_converged = 2 s(2N steps) - s(N steps)), and the K of the text's own example (200 equal steps) is printed next
to it as a check that the example lands inside the tolerance.

Run:  python model_fixed.py      (writes ./ws_fixed/ and ./answer_fixed.json next to this file; about 1-2 min)
"""
import json
import os
import time

import flopy
import numpy as np
from scipy.optimize import brentq

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
D = 20.0
NCOL, NROW = 100, 75                   # 2000 m x 1500 m
K, B, S = 15.0, 25.0, 4.0e-4           # aquifer K (m/d), thickness (m), storativity (-)
WF = 0.30                              # gouge width (m)
FAULT_X, FAULT_Y0, FAULT_Y1 = 1000.0, 300.0, 1200.0
HW, HE = 52.0, 48.0
Q = 400.0 * 3.785411784e-3 * 1440.0    # 400 US gal/min -> 2180.397 m3/d
WELL = (1310.0, 750.0)
OBSW = (690.0, 750.0)
S_OBS = 0.721                          # observed drawdown at OBS-W after 2 days (m)
T_TEST = 2.0                           # d
N_RICH = 500                           # Richardson pair: N_RICH and 2 N_RICH equal steps
NRUN = [0]


def rc(x, y):
    return int((NROW * D - y) // D), int(x // D)


def forward(ws, kf, nstp=200, tsmult=1.0, dvclose=1e-10):
    """Drawdown (m) at OBS-W at the end of the 2-day test for gouge conductivity kf (m/d)."""
    NRUN[0] += 1
    sim = flopy.mf6.MFSimulation(sim_name="hfl02", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, time_units="days", perioddata=[(1.0, 1, 1.0), (T_TEST, nstp, tsmult)])
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=dvclose, inner_dvclose=dvclose / 10.0,
                         outer_maximum=100, inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=0.0, botm=-B)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K)
    # storativity -> specific storage S/b; period 1 steady state (pre-test regional flow), period 2 transient
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=S / B, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    chd = [[(0, i, 0), HW] for i in range(NROW)] + [[(0, i, NCOL - 1), HE] for i in range(NROW)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    jf = int(FAULT_X // D)             # barrier between columns jf-1 (centre 990 m) and jf (centre 1010 m)
    rows = [i for i in range(NROW) if FAULT_Y0 < NROW * D - (i + 0.5) * D < FAULT_Y1]   # 45 rows, centres 310..1190 m
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=[[(0, i, jf - 1), (0, i, jf), kf / WF] for i in rows])
    wi, wj = rc(*WELL)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: [[(0, wi, wj), -Q]]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MODFLOW 6 did not end normally"
    hds = gwf.output.head()
    oi, oj = rc(*OBSW)
    h0 = hds.get_data(kstpkper=(0, 0))[0, oi, oj]
    h1 = hds.get_data(kstpkper=(nstp - 1, 1))[0, oi, oj]
    return float(h0 - h1)


def drawdown_converged(ws, kf, n=N_RICH, dvclose=1e-10):
    """Time-converged drawdown: Richardson extrapolation of two equal-step runs (n and 2n steps)."""
    return 2.0 * forward(ws, kf, nstp=2 * n, dvclose=dvclose) - forward(ws, kf, nstp=n, dvclose=dvclose)


def calibrate(fun, lo=1e-4, hi=1.0, xtol=1e-7):
    """Root of fun(K) = S_OBS on log K (the response is monotone in the stated range)."""
    g = lambda lk: fun(float(np.exp(lk))) - S_OBS
    return float(np.exp(brentq(g, np.log(lo), np.log(hi), xtol=xtol, rtol=1e-12)))


def run(ws, n=N_RICH, dvclose=1e-10):
    # (1) the example of the text: 200 equal steps of 0.01 d, over the stated range 1e-4 .. 1 m/d
    k200 = calibrate(lambda kf: forward(ws, kf, nstp=200, dvclose=dvclose))
    # (2) the time-converged value, bracketed around (1)
    kconv = calibrate(lambda kf: drawdown_converged(ws, kf, n=n, dvclose=dvclose), lo=0.9 * k200, hi=1.02 * k200)
    info = {"K_200_equal_steps_m_per_d": k200,
            "K_200_equal_steps_vs_converged_percent": 100.0 * (k200 / kconv - 1.0),
            "richardson_pair_steps": [n, 2 * n],
            "drawdown_200_equal_steps_at_converged_K_m": forward(ws, kconv, nstp=200, dvclose=dvclose),
            "hydchr_converged_1_per_d": kconv / WF, "mf6_runs": NRUN[0]}
    return {"K_gouge_m_per_d": kconv}, info


if __name__ == "__main__":
    t0 = time.time()
    ans, info = run(os.path.join(HERE, "ws_fixed"))
    info["runtime_s"] = round(time.time() - t0, 1)
    print(json.dumps(ans, indent=1))
    print(json.dumps(info, indent=1))
    with open(os.path.join(HERE, "answer_fixed.json"), "w") as f:
        json.dump(ans, f, indent=1)
