"""EPX03 reference: pumping schedule from a time-series (TS) file, drawdown recorded with OBS.

Confined Theis aquifer; the WEL rate is a STEPWISE time series; drawdown at an observation well
read from the OBS csv. Verification: Theis superposition + grid/time-step refinement.
Run: python model.py | --verify | --traps
"""
import json, os, sys
import numpy as np
import pandas as pd
from scipy.special import exp1
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
# MF6 run folders live outside the project tree (scratch); only small json results are kept in HERE
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))


def trap_out(name, res):
    d = os.path.join(HERE, "traps", name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "trap_answer.json"), "w") as f:
        json.dump(res, f, indent=1)

K = 18.0                    # m/d
TOP, BOT = 60.0, 30.0       # b = 30 m
T = K * (TOP - BOT)
S = 3.0e-4
SS = S / (TOP - BOT)
H0 = 100.0
SCHED = [(0.0, 2600.0), (0.5, 1100.0), (1.75, 0.0), (3.0, 0.0)]   # m3/d, stepwise
ROBS = 75.0
TIMES = (1.5, 2.5)


def tele(dc=5.0, ncore=61, mult=1.15, half=10000.0):
    core = np.full(ncore, dc)
    out, d, x = [], dc, ncore * dc / 2
    while x < half:
        d *= mult
        out.append(d); x += d
    out = np.array(out)
    return np.r_[out[::-1], core, out]


def build_run(ws, dc=5.0, mult=1.15, dt=0.02, method="stepwise"):
    delr = tele(dc=dc, ncore=int(round(305.0 / dc)) | 1, mult=mult)
    n = len(delr)
    ic = n // 2
    xc = np.cumsum(delr) - delr / 2
    xc -= xc[ic]
    jo = int(np.argmin(np.abs(xc - ROBS)))
    assert abs(xc[jo] - ROBS) < 1e-6, xc[jo]
    nstp = int(round(3.0 / dt))
    sim = flopy.mf6.MFSimulation(sim_name="epx03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(3.0, nstp, 1.0)], time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-8, inner_dvclose=1e-10, inner_maximum=300)
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=n, ncol=n, delr=delr, delc=delr, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=K)
    flopy.mf6.ModflowGwfsto(g, iconvert=0, ss=SS, transient={0: True})
    flopy.mf6.ModflowGwfic(g, strt=H0)
    wel = flopy.mf6.ModflowGwfwel(g, stress_period_data=[[(0, ic, ic), "pumping"]])
    wel.ts.initialize(filename="pump.ts", timeseries=[(t, -q) for t, q in SCHED],
                      time_series_namerecord="pumping", interpolation_methodrecord=method)
    obs = flopy.mf6.ModflowUtlobs(g, continuous={"gwf.obs.csv": [("obs_well", "HEAD", (0, ic, jo))]})
    flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "gwf.obs.csv"))
    out = {}
    for t in TIMES:
        h = float(np.interp(t, df.time, df.OBS_WELL))
        out[f"drawdown_t{t:g}d_m"] = H0 - h
    return out, len(delr)


def theis(t):
    s, qprev = 0.0, 0.0
    for ts, q in SCHED:
        if t > ts:
            s += (q - qprev) / (4 * np.pi * T) * exp1(ROBS ** 2 * S / (4 * T * (t - ts)))
        qprev = q
    return s


def keyname(t):
    return {1.5: "drawdown_day1p5_m", 2.5: "drawdown_day2p5_m"}[t]


if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {"theis": {keyname(t): theis(t) for t in TIMES}}
        for tag, kw in {"coarse_7.5m": dict(dc=7.5), "primary_5m": {}, "fine_2.5m_mult1.1": dict(dc=2.5, mult=1.1),
                        "dt0.005": dict(dt=0.005)}.items():
            r, n = build_run(os.path.join(WORK, tag), **kw)
            out[tag] = {keyname(t): r[f"drawdown_t{t:g}d_m"] for t in TIMES}
            out[tag]["ncol"] = n
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        ws = os.path.join(WORK, "traps", "ts_linear_interpolation")
        r, _ = build_run(ws, method="linear")
        r = {keyname(t): r[f"drawdown_t{t:g}d_m"] for t in TIMES}
        trap_out(os.path.basename(ws), r); print(r)
    else:
        r, n = build_run(os.path.join(WORK, "primary"), dc=2.5, mult=1.1)
        ans = {keyname(t): r[f"drawdown_t{t:g}d_m"] for t in TIMES}
        print(ans, {keyname(t): theis(t) for t in TIMES})
        json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
