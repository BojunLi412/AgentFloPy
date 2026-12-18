"""EPX05 reference: rule-based pump shut-off through the MODFLOW 6 API (modflowapi / libmf6.so).

Confined aquifer, planned WEL schedule in two stress periods (2000 m3/d days 0-2, 1500 m3/d days 2-5).
Rule: at the end of each 0.05-d time step, if drawdown at the wetland piezometer (50 m east) >= 3.20 m,
the pump is off from the next time step to the end (overrides the planned schedule).
Graded: volume pumped (m3) and drawdown at the piezometer at day 5.
Run: python model.py | --verify | --traps
"""
import json, os, sys
import numpy as np
from scipy.special import exp1
import flopy
from modflowapi import ModflowApi

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
HERE = os.path.dirname(os.path.abspath(__file__))
# MF6 run folders live outside the project tree (scratch); only small json results are kept in HERE
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))


def trap_out(name, res):
    d = os.path.join(HERE, "traps", name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "trap_answer.json"), "w") as f:
        json.dump(res, f, indent=1)

K, TOP, BOT = 12.0, 25.0, 0.0
T = K * (TOP - BOT)
S = 2.0e-4
H0 = 40.0
Q1, Q2 = 2000.0, 1500.0
DT = 0.05
THRESH = 3.20
RMON = 50.0


def tele(dc=5.0, ncore=61, mult=1.15, half=10000.0):
    core = np.full(ncore, dc)
    out, d, x = [], dc, ncore * dc / 2
    while x < half:
        d *= mult
        out.append(d); x += d
    out = np.array(out)
    return np.r_[out[::-1], core, out]


def write_model(ws, dc=2.5, mult=1.1, sched=None):
    delr = tele(dc=dc, ncore=int(round(205.0 / dc)) | 1, mult=mult)
    n = len(delr); ic = n // 2
    xc = np.cumsum(delr) - delr / 2; xc -= xc[ic]
    jo = int(np.argmin(np.abs(xc - RMON))); assert abs(xc[jo] - RMON) < 1e-6
    sim = flopy.mf6.MFSimulation(sim_name="epx05", sim_ws=ws, exe_name=MF6)
    if sched is None:
        pdata = [(2.0, int(round(2.0 / DT)), 1.0), (3.0, int(round(3.0 / DT)), 1.0)]
        spd = {0: [[(0, ic, ic), -Q1]], 1: [[(0, ic, ic), -Q2]]}
    else:  # explicit schedule: list of (perlen, rate)
        pdata = [(pl, int(round(pl / DT)), 1.0) for pl, _ in sched]
        spd = {i: [[(0, ic, ic), -q]] for i, (_, q) in enumerate(sched)}
    flopy.mf6.ModflowTdis(sim, nper=len(pdata), perioddata=pdata, time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-8, inner_dvclose=1e-10, inner_maximum=300)
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=n, ncol=n, delr=delr, delc=delr, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=K)
    flopy.mf6.ModflowGwfsto(g, iconvert=0, ss=S / (TOP - BOT), transient={0: True})
    flopy.mf6.ModflowGwfic(g, strt=H0)
    flopy.mf6.ModflowGwfwel(g, stress_period_data=spd)
    flopy.mf6.ModflowUtlobs(g, continuous={"gwf.obs.csv": [("piezo", "HEAD", (0, ic, jo))]})
    flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    return n, ic, jo


def run_api(ws, enforce_every_step=True, **kw):
    n, ic, jo = write_model(ws, **kw)
    mf6 = ModflowApi(LIB, working_directory=ws)
    mf6.initialize()
    node = ic * n + jo  # 0-based node of the piezometer (single layer, no inactive cells)
    xh = mf6.get_value_ptr(mf6.get_var_address("X", "GWF"))
    qptr = mf6.get_value_ptr(mf6.get_var_address("Q", "GWF", "WEL_0"))
    t_end = mf6.get_end_time()
    off, t_off, vol, hist = False, None, 0.0, []
    while mf6.get_current_time() < t_end - 1e-9:
        t0 = mf6.get_current_time()
        mf6.prepare_time_step(mf6.get_time_step())
        if off and (enforce_every_step or not hasattr(run_api, "_set")):
            qptr[0] = 0.0
            run_api._set = True
        q_step = -float(qptr[0])
        mf6.do_time_step()
        mf6.finalize_time_step()
        t = mf6.get_current_time()
        vol += q_step * (t - t0)
        s = H0 - float(xh[node])
        hist.append((t, q_step, s))
        if not off and s >= THRESH:
            off, t_off = True, t
    mf6.finalize()
    if hasattr(run_api, "_set"):
        del run_api._set
    return {"volume_pumped_m3": vol, "drawdown_piezometer_day5_m": hist[-1][2], "t_off_d": t_off,
            "q_last_step": hist[-1][1], "s_at_toff": [h[2] for h in hist if abs(h[0] - t_off) < 1e-9][0]}, hist


def theis_resid(t, t_off):
    u = lambda tt: RMON ** 2 * S / (4 * T * tt)
    return Q1 / (4 * np.pi * T) * (exp1(u(t)) - exp1(u(t - t_off)))


def theis(t):
    return Q1 / (4 * np.pi * T) * exp1(RMON ** 2 * S / (4 * T * t))


if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {}
        # crossing time from Theis (continuous) and the margin to the step ends
        from scipy.optimize import brentq
        tstar = brentq(lambda t: theis(t) - THRESH, 0.01, 2.0)
        out["theis_crossing_time_d"] = tstar
        out["theis_s_at_0.30_0.35"] = [theis(0.30), theis(0.35)]
        for tag, kw in {"api_core5m": dict(dc=5.0, mult=1.15), "api_core2.5m": {},
                        "api_core1.25m": dict(dc=1.25, mult=1.08)}.items():
            r, _ = run_api(os.path.join(WORK, tag), **kw)
            out[tag] = r
        t_off = out["api_core2.5m"]["t_off_d"]
        out["theis_residual_day5_given_toff"] = theis_resid(5.0, t_off)
        out["theis_volume_given_toff"] = Q1 * t_off
        # alternative formulation: plain mf6 run with the schedule fixed at the API shut-off time
        import pandas as pd
        ws = os.path.join(WORK, "noapi_fixed_schedule")
        write_model(ws, sched=[(t_off, Q1), (5.0 - t_off, 0.0)])
        flopy.mf6.MFSimulation.load(sim_ws=ws, verbosity_level=0, exe_name=MF6).run_simulation(silent=True)
        df = pd.read_csv(os.path.join(ws, "gwf.obs.csv"))
        out["noapi_fixed_schedule_drawdown_day5"] = H0 - float(df.PIEZO.iloc[-1])
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        ws = os.path.join(WORK, "traps", "set_rate_once_overwritten_by_period2")
        r, _ = run_api(ws, enforce_every_step=False)
        trap_out(os.path.basename(ws), r); print(r)
    else:
        r, hist = run_api(os.path.join(WORK, "primary"))
        print(r)
        json.dump({"volume_pumped_m3": r["volume_pumped_m3"], "drawdown_piezometer_day5_m": r["drawdown_piezometer_day5_m"]},
                  open(os.path.join(HERE, "answer.json"), "w"), indent=1)
