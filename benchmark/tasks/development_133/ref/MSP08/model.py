"""MSP08 reference: municipal well throttled at run time (MF6 API) to protect a wetland sentinel head.
Rule: at the end of each day read the sentinel head h_s; for the next day
   h_s < 27.0 m  -> rate = 0.8 x current rate
   h_s > 27.3 m  -> rate = min(1.1 x current rate, nominal)
   otherwise     -> unchanged.
Day 1 runs at the nominal rate. Unconfined aquifer (Sy), river on the west edge, 180 dry-season days."""
import json, os, sys
import numpy as np
import flopy
from modflowapi import ModflowApi

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
N, D = 41, 50.0
TOP, BOT = 30.0, 0.0
K, SY, SS = 12.0, 0.12, 1.0e-5
RIV_STAGE, RIV_BOT, RIV_COND = 26.0, 24.0, 400.0
RCH_WET = 0.25 / 365.25           # 250 mm/yr, used only for the initial steady state
Q_NOM = 46.3 * 86.4               # 46.3 L/s -> m3/d
WELL, SENT = (20, 20), (20, 26)   # row, col; sentinel 300 m east of the well
H_LOW, H_HIGH = 27.0, 27.3
NDAY = 180


def build(ws, sy=SY, iconvert=1, newton=True, dvclose=1e-7):
    sim = flopy.mf6.MFSimulation(sim_name="msp08", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (float(NDAY), NDAY, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="" if newton else None)
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=dvclose, inner_dvclose=dvclose * 0.01,
                         linear_acceleration="bicgstab")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=N, ncol=N, delr=D, delc=D, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=1)
    flopy.mf6.ModflowGwfic(gwf, strt=27.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, ss=SS, sy=sy, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[[(0, i, 0), RIV_STAGE, RIV_COND, RIV_BOT] for i in range(N)])
    flopy.mf6.ModflowGwfrcha(gwf, recharge={0: RCH_WET, 1: 0.0})
    flopy.mf6.ModflowGwfwel(gwf, pname="mw", stress_period_data={0: [[(0, *WELL), 0.0]], 1: [[(0, *WELL), -Q_NOM]]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)


def run(ws, lag=0, sy=SY, iconvert=1, q_nom=Q_NOM, newton=True, dvclose=1e-7, write_bound=False):
    build(ws, sy=sy, iconvert=iconvert, newton=newton, dvclose=dvclose)
    mf6 = ModflowApi(LIB, working_directory=ws)
    mf6.initialize()
    head = mf6.get_value_ptr(mf6.get_var_address("X", "GWF"))
    # WEL rates are held in the package's Q array in MF6 6.8 (BOUND is not used by WEL any more)
    qw = mf6.get_value_ptr(mf6.get_var_address("BOUND" if write_bound else "Q", "GWF", "MW"))
    ks = SENT[0] * N + SENT[1]
    rate = q_nom
    rates = []       # rate decided for each operating day
    hs_end = []
    kper_day = 0
    while mf6.get_current_time() < mf6.get_end_time():
        dt = mf6.get_time_step()
        mf6.prepare_time_step(dt)
        t_start = mf6.get_current_time() - mf6.get_time_step()
        if t_start >= 1.0 - 1e-9:      # operating days (period 2)
            if hs_end:
                # rule using the sentinel head at the end of the previous day (or 'lag' days earlier for the trap)
                h = hs_end[-1 - lag] if len(hs_end) > lag else None
                if h is not None:
                    if h < H_LOW:
                        rate = 0.8 * rate
                    elif h > H_HIGH:
                        rate = min(1.1 * rate, q_nom)
            if write_bound:
                qw[0, 0] = -rate
            else:
                qw[0] = -rate
            rates.append(rate)
        mf6.prepare_solve()
        kiter, conv = 0, False
        while kiter < 200:
            conv = mf6.solve()
            kiter += 1
            if conv:
                break
        assert conv
        mf6.finalize_solve()
        mf6.finalize_time_step()
        if t_start >= 1.0 - 1e-9:
            hs_end.append(float(head[ks]))
    mf6.finalize()
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc"))
    vol = 0.0
    for rec, t in zip(cbc.get_data(text="WEL"), cbc.get_times()):
        if t > 1.0 + 1e-9:
            vol += -float(rec["q"].sum()) * 1.0
    return {"volume_pumped_180d_m3": vol, "sentinel_head_day180_m": hs_end[-1],
            "_rate_day180": rates[-1], "_min_sentinel": min(hs_end), "_vol_api_rates": float(sum(rates[1:]) if False else sum(rates))}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    args = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    ws = args.pop("ws", os.path.join(here, "run"))
    ans = run(ws, **args)
    print(ans)
    out = {k: v for k, v in ans.items() if not k.startswith("_")}
    json.dump(out, open(os.path.join(here, "answer.json") if ws.endswith("run") else os.path.join(ws, "result.json"), "w"), indent=1)
