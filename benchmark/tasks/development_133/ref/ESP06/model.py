"""ESP06 reference: single-cell fault-bounded compartment; pump on/off rule applied at run time through the MF6 API.
Rule (from the task): at the end of each day the head is read; a running pump is stopped for the next day if the head
is below 80.0 m; a stopped pump is restarted for the next day if the head is above 85.0 m."""
import json, os, sys
import numpy as np
import flopy
from modflowapi import ModflowApi

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
AREA = 2000.0 * 1250.0
S, BTH = 5.0e-4, 25.0
Q_PUMP, Q_IN = 1800.0, 400.0
H0, H_OFF, H_ON = 100.0, 80.0, 85.0
NDAY = 365


def build(ws):
    sim = flopy.mf6.MFSimulation(sim_name="esp06", sim_ws=ws, exe_name=MF6, memory_print_option="all")
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(float(NDAY), NDAY, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-10, inner_dvclose=1e-12)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=2000.0, delc=1250.0, top=0.0, botm=-BTH)
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=S / BTH, transient=True)
    flopy.mf6.ModflowGwfwel(gwf, pname="pump", stress_period_data=[[(0, 0, 0), -Q_PUMP]], save_flows=True)
    flopy.mf6.ModflowGwfwel(gwf, pname="inflow", filename="gwf.inflow.wel",
                            stress_period_data=[[(0, 0, 0), Q_IN]], save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    return sim


def run(ws, lag=0):
    """lag=0: correct rule (decision from head at end of day d sets pump for day d+1).
    lag=1: trap variant, decision applied one day late."""
    build(ws)
    mf6 = ModflowApi(LIB, working_directory=ws)
    mf6.initialize()
    qwel = mf6.get_value_ptr(mf6.get_var_address("Q", "GWF", "PUMP"))  # WEL rates live in Q (not BOUND) in MF6 6.8
    head = mf6.get_value_ptr(mf6.get_var_address("X", "GWF"))
    pump_on = True
    decisions = []
    hist = []
    while mf6.get_current_time() < mf6.get_end_time():
        h_prev = float(head[0])
        if hist:  # decide for the coming day from the head at the end of the previous day
            if pump_on and h_prev < H_OFF:
                new = False
            elif (not pump_on) and h_prev > H_ON:
                new = True
            else:
                new = pump_on
            decisions.append(new)
            pump_on = decisions[-1 - lag] if len(decisions) > lag else True
        dt = mf6.get_time_step()
        mf6.prepare_time_step(dt)
        qwel[0] = -Q_PUMP if pump_on else 0.0
        mf6.do_time_step()
        mf6.finalize_time_step()
        hist.append((mf6.get_current_time(), float(head[0]), pump_on))
    mf6.finalize()
    # pumped volume from the MF6 budget file (independent of the bookkeeping above)
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc"))
    vol_cbc = 0.0
    for rec in cbc.get_data(text="WEL"):
        vol_cbc += -float(rec["q"][rec["q"] < 0].sum()) * 1.0   # daily steps, dt = 1 d
    h_end = float(flopy.utils.HeadFile(os.path.join(ws, "gwf.hds")).get_data(totim=float(NDAY)).ravel()[0])
    return {"volume_pumped_m3": vol_cbc, "head_day365_m": h_end, "_days_on": int(sum(x[2] for x in hist))}


def closed_form(lag=0):
    h, on, dec, vol = H0, True, [], 0.0
    for d in range(1, NDAY + 1):
        if d > 1:
            new = (False if (on and h < H_OFF) else True if ((not on) and h > H_ON) else on)
            dec.append(new)
            on = dec[-1 - lag] if len(dec) > lag else True
        h = h + ((Q_IN - (Q_PUMP if on else 0.0)) / (S * AREA))
        vol += Q_PUMP if on else 0.0
    return {"volume_pumped_m3": vol, "head_day365_m": h}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    lag = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    ws = os.path.join(here, "run") if lag == 0 else os.path.join(here, "traps", f"lag{lag}")
    ans = run(ws, lag=lag)
    out = {k: v for k, v in ans.items() if not k.startswith("_")}
    if lag == 0:
        json.dump(out, open(os.path.join(here, "answer.json"), "w"), indent=1)
    else:
        json.dump(out, open(os.path.join(ws, "result.json"), "w"), indent=1)
    print(ans, "closed form", closed_form(lag))
