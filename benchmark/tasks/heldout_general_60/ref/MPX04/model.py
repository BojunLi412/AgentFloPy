"""MPX04 reference: managed-aquifer-recharge basin operated by a head rule through the MODFLOW 6 API.

Unconfined aquifer; natural recharge (RCH, wet/dry stress periods), irrigation well (WEL, two periods).
Basin (100 m x 100 m, 25 cells) receives 30 L/s when ON, spread uniformly over its footprint.
Rule: the basin is ON during day k+1 if the head at the basin-centre piezometer at the end of day k is
below 44.0 m (day 1 uses the initial head). Implemented by rewriting the basin cells' recharge after
prepare_time_step on EVERY step (survives the RCH re-read at the start of stress period 2).
Graded: total volume infiltrated by the basin (m3, days 0-150) and the head at monitoring well MW-2 at day 150.
Run: python model.py | --verify | --traps
"""
import json, os, sys
import numpy as np
import flopy
from modflowapi import ModflowApi

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))

L, D = 2000.0, 20.0
TOP, BOT = 50.0, 0.0
K, SY, SS = 6.0, 0.15, 1.0e-5
H_W, H_E, H0 = 40.0, 38.0, 39.0
R_WET, R_DRY = 2.0e-3, 0.1e-3          # mm/d -> m/d
Q_WELL = (1500.0, 3000.0)              # m3/d, period 1 / period 2
XWELL, YWELL = 1410.0, 990.0
BASIN = (640.0, 740.0, 940.0, 1040.0)
XP, YP = 690.0, 990.0
Q_BASIN = 30.0e-3 * 86400.0            # 30 L/s -> m3/d
H_THR = 44.0
XM, YM = 1090.0, 990.0                 # monitoring well MW-2
PER = (60.0, 90.0)


def write_model(ws, iconvert=1, dt=1.0):
    n = int(L / D)
    xc = (np.arange(n) + 0.5) * D; yc = L - (np.arange(n) + 0.5) * D
    X, Y = np.meshgrid(xc, yc)
    inb = (X > BASIN[0]) & (X < BASIN[1]) & (Y > BASIN[2]) & (Y < BASIN[3])
    bcells = list(zip(*np.where(inb)))
    sim = flopy.mf6.MFSimulation(sim_name="mpx04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(p, int(round(p / dt)), 1.0) for p in PER], time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-8, outer_maximum=200,
                         inner_maximum=300, linear_acceleration="bicgstab")
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=n, ncol=n, delr=D, delc=D, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=K)
    flopy.mf6.ModflowGwfsto(g, iconvert=iconvert, sy=SY, ss=SS, transient={0: True})
    flopy.mf6.ModflowGwfic(g, strt=H0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, i, 0), H_W] for i in range(n)] +
                                                 [[(0, i, n - 1), H_E] for i in range(n)])
    allc = [(0, i, j) for i in range(n) for j in range(n)]
    flopy.mf6.ModflowGwfrch(g, stress_period_data={0: [[c, R_WET] for c in allc], 1: [[c, R_DRY] for c in allc]},
                            save_flows=True)
    iw, jw = int((L - YWELL) // D), int(XWELL // D)
    flopy.mf6.ModflowGwfwel(g, stress_period_data={0: [[(0, iw, jw), -Q_WELL[0]]], 1: [[(0, iw, jw), -Q_WELL[1]]]})
    flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ip, jp = int((L - YP) // D), int(XP // D)
    return n, bcells, (ip, jp)


def run(ws, iconvert=1, write_every_step=True, per_cell_total=False, dt=1.0):
    n, bcells, (ip, jp) = write_model(ws, iconvert=iconvert, dt=dt)
    mf6 = ModflowApi(LIB, working_directory=ws)
    mf6.initialize()
    rch = mf6.get_value_ptr(mf6.get_var_address("RECHARGE", "GWF", "RCH_0"))
    nodel = mf6.get_value_ptr(mf6.get_var_address("NODELIST", "GWF", "RCH_0"))
    x = mf6.get_value_ptr(mf6.get_var_address("X", "GWF"))
    pnode = ip * n + jp
    bnodes = {i * n + j for i, j in bcells}
    area = 25 * D * D
    flux = Q_BASIN / area if not per_cell_total else Q_BASIN / (D * D)
    h_prev = H0
    mnode = int((L - YM) // D) * n + int(XM // D)
    vol_book, vol_true, days_on, state_prev = 0.0, 0.0, 0, None
    on = None
    t_end = mf6.get_end_time()
    while mf6.get_current_time() < t_end - 1e-9:
        t0 = mf6.get_current_time()
        mf6.prepare_time_step(mf6.get_time_step())
        dtt = mf6.get_current_time() - t0
        bidx = np.array([k for k in range(len(nodel)) if nodel[k] - 1 in bnodes])   # list order after (re)read
        assert len(bidx) == 25
        newday = abs(t0 - round(t0)) < 1e-9
        if newday:
            on = h_prev < H_THR                    # decision from the end of the previous day
        base = R_WET if t0 < PER[0] - 1e-9 else R_DRY
        if write_every_step or on != state_prev:
            rch[bidx] = base + (flux if on else 0.0)
        state_prev = on
        vol_true += (rch[bidx].sum() - 25 * base) * D * D * dtt   # basin water actually applied this step
        mf6.do_time_step()
        mf6.finalize_time_step()
        if on:
            vol_book += Q_BASIN * dtt * (25 if per_cell_total else 1)
            days_on += dtt
        h_prev = float(x[pnode])
    mf6.finalize()
    return {"basin_volume_infiltrated_m3": vol_book, "head_MW2_day150_m": float(x[mnode]), "head_piezometer_day150_m": h_prev,
            "volume_actually_applied_m3": vol_true, "days_on": days_on}


KEYS = ("basin_volume_infiltrated_m3", "head_MW2_day150_m")

if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {"primary": run(os.path.join(WORK, "primary"))}
        # alternative formulation: no API, basin as a second RCH package with the ON/OFF day schedule replayed
        import flopy.utils
        hist = []
        ws = os.path.join(WORK, "replay")
        n, bcells, (ip, jp) = write_model(os.path.join(WORK, "primary_sched"))
        # recover the daily ON/OFF schedule from the primary run by re-running the controller and recording it
        mf6 = ModflowApi(LIB, working_directory=os.path.join(WORK, "primary_sched")); mf6.initialize()
        rch = mf6.get_value_ptr(mf6.get_var_address("RECHARGE", "GWF", "RCH_0"))
        nodel = mf6.get_value_ptr(mf6.get_var_address("NODELIST", "GWF", "RCH_0"))
        x = mf6.get_value_ptr(mf6.get_var_address("X", "GWF"))
        bn = {i * n + j for i, j in bcells}
        h_prev = H0
        while mf6.get_current_time() < mf6.get_end_time() - 1e-9:
            t0 = mf6.get_current_time(); mf6.prepare_time_step(0.0)
            bidx = np.array([k for k in range(len(nodel)) if nodel[k] - 1 in bn])
            on = h_prev < H_THR; hist.append(on)
            base = R_WET if t0 < PER[0] - 1e-9 else R_DRY
            rch[bidx] = base + (Q_BASIN / (25 * D * D) if on else 0.0)
            mf6.do_time_step(); mf6.finalize_time_step(); h_prev = float(x[ip * n + jp])
        mf6.finalize()
        # replay: one stress period per day, second RCH package for the basin
        sim = flopy.mf6.MFSimulation(sim_name="replay", sim_ws=ws, exe_name=MF6)
        flopy.mf6.ModflowTdis(sim, nper=150, perioddata=[(1.0, 1, 1.0)] * 150)
        flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-8, outer_maximum=200,
                             inner_maximum=300, linear_acceleration="bicgstab")
        g = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="NEWTON")
        flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=n, ncol=n, delr=D, delc=D, top=TOP, botm=BOT)
        flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=K)
        flopy.mf6.ModflowGwfsto(g, iconvert=1, sy=SY, ss=SS, transient={0: True})
        flopy.mf6.ModflowGwfic(g, strt=H0)
        flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, i, 0), H_W] for i in range(n)] + [[(0, i, n - 1), H_E] for i in range(n)])
        flopy.mf6.ModflowGwfrcha(g, recharge={0: R_WET, 60: R_DRY})
        iw, jw = int((L - YWELL) // D), int(XWELL // D)
        flopy.mf6.ModflowGwfwel(g, stress_period_data={0: [[(0, iw, jw), -Q_WELL[0]]], 60: [[(0, iw, jw), -Q_WELL[1]]]})
        bas = {k: ([[(0, i, j), Q_BASIN / (25 * D * D)] for i, j in bcells] if on else []) for k, on in enumerate(hist)}
        flopy.mf6.ModflowGwfrch(g, stress_period_data=bas, pname="basin")
        flopy.mf6.ModflowUtlobs(g, continuous={"p.csv": [("p", "HEAD", (0, ip, jp)),
                                                         ("mw2", "HEAD", (0, int((L - YM) // D), int(XM // D)))]})
        sim.write_simulation(silent=True); sim.run_simulation(silent=True)
        import pandas as pd
        df = pd.read_csv(os.path.join(ws, "p.csv"))
        out["replay_no_api"] = {"head_piezometer_day150_m": float(df.P.iloc[-1]), "head_MW2_day150_m": float(df.MW2.iloc[-1]),
                                "basin_volume_infiltrated_m3": sum(hist) * Q_BASIN, "days_on": int(sum(hist))}
        out["dt_0.5_daily_decisions"] = run(os.path.join(WORK, "dt05"), dt=0.5)
        out["dt_0.25_daily_decisions"] = run(os.path.join(WORK, "dt025"), dt=0.25)
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        def trap_out(name, res):
            dd = os.path.join(HERE, "traps", name); os.makedirs(dd, exist_ok=True)
            json.dump(res, open(os.path.join(dd, "trap_answer.json"), "w"), indent=1); print(name, res)
        trap_out("basin_rate_written_only_on_switch_lost_at_period2_reread", run(os.path.join(WORK, "t1"), write_every_step=False))
        trap_out("basin_rate_applied_per_cell_not_total", run(os.path.join(WORK, "t2"), per_cell_total=True))
        trap_out("sto_iconvert0_sy_ignored", run(os.path.join(WORK, "t3"), iconvert=0))
    else:
        r = run(os.path.join(WORK, "primary"))
        print(r)
        json.dump({k: r[k] for k in KEYS}, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
