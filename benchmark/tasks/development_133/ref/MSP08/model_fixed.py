"""MSP08 reference for the fixed request text (text fix 2026-11-16).

Municipal well throttled at run time (MODFLOW 6 API) to protect a wetland sentinel head.
Rule: day 1 runs at the nominal rate; at the end of each day read the sentinel head h; for the next day
   h < 27.0 m  -> rate = 0.8 x current rate
   h > 27.3 m  -> rate = min(1.1 x current rate, nominal)
   otherwise   -> unchanged.
Unconfined aquifer (Sy), river on the west edge, 1-day steady state with recharge, then 180 dry-season days.

The fixed text names the formulation: MODFLOW 6's STANDARD formulation, no NEWTON option. That is what the
present key was computed with (the original script passed newtonoptions="" to flopy, which writes no NEWTON
keyword). Here the keyword is left out explicitly and the written name file is checked.

Run:  python model_fixed.py      (writes ./ws_fixed/ and ./answer_fixed.json next to this file; a few seconds)
"""
import json
import os
import time

import numpy as np
import flopy
from modflowapi import ModflowApi

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
HERE = os.path.dirname(os.path.abspath(__file__))
N, D = 41, 50.0
TOP, BOT = 30.0, 0.0
K, SY, SS = 12.0, 0.12, 1.0e-5
RIV_STAGE, RIV_BOT, RIV_COND = 26.0, 24.0, 400.0
RCH_M_PER_YR = 0.25               # 250 mm/yr, used only for the initial steady state
Q_NOM = 46.3 * 86.4               # 46.3 L/s -> 4000.32 m3/d
XW, XS, YWS = 1025.0, 1325.0, 1025.0   # well (row 21, col 21) and sentinel (row 21, col 27): cell-centre coordinates
H_LOW, H_HIGH = 27.0, 27.3
NDAY = 180


def build(ws, newton=False, dvclose=1e-7, year=365.25, refine=1, ims_kw=None, strt=27.0):
    """The defaults are the reference. The options are for checks only:
    newton: the other formulation; dvclose / ims_kw: solver settings (ims_kw = {} gives the MF6 default solver);
    year: days per year used for the 250 mm/yr of the initial steady state; strt: starting head of that solve;
    refine: an odd number > 1 splits every cell refine x refine, except that the river column keeps its 50 m
    width (its conductance is split per row)."""
    delr = np.array([D] + [D / refine] * ((N - 1) * refine))
    delc = np.full(N * refine, D / refine)
    nrow, ncol = len(delc), len(delr)
    xc = np.cumsum(delr) - delr / 2
    yc = np.cumsum(delc) - delc / 2          # distance from the north edge
    rw, cw, cs = (int(np.argmin(abs(yc - YWS))), int(np.argmin(abs(xc - XW))), int(np.argmin(abs(xc - XS))))
    assert abs(yc[rw] - YWS) < 1e-6 and abs(xc[cw] - XW) < 1e-6 and abs(xc[cs] - XS) < 1e-6
    sim = flopy.mf6.MFSimulation(sim_name="msp08", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (float(NDAY), NDAY, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON" if newton else None)
    if ims_kw is not None:
        flopy.mf6.ModflowIms(sim, **ims_kw)
    else:
        flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=dvclose, inner_dvclose=dvclose * 0.01,
                             linear_acceleration="bicgstab", outer_maximum=300, inner_maximum=500)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=1)                     # unconfined (convertible)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=SS, sy=SY, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[[(0, i, 0), RIV_STAGE, RIV_COND / refine, RIV_BOT]
                                                     for i in range(nrow)])
    flopy.mf6.ModflowGwfrcha(gwf, recharge={0: RCH_M_PER_YR / year, 1: 0.0})
    flopy.mf6.ModflowGwfwel(gwf, pname="mw", stress_period_data={0: [[(0, rw, cw), 0.0]], 1: [[(0, rw, cw), -Q_NOM]]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    nam = open(os.path.join(ws, "gwf.nam")).read().upper()
    assert ("NEWTON" in nam) == bool(newton), "formulation in the written name file is not the one requested"
    return ncol, rw, cw, cs


def run(ws, **kw):
    ncol, rw, cw, cs = build(ws, **kw)
    mf6 = ModflowApi(LIB, working_directory=ws)
    mf6.initialize()
    head = mf6.get_value_ptr(mf6.get_var_address("X", "GWF"))
    qw = mf6.get_value_ptr(mf6.get_var_address("Q", "GWF", "MW"))      # WEL rates live in the package's Q array
    ks, kw_ = rw * ncol + cs, rw * ncol + cw
    rate = Q_NOM
    rates, hs_end, hw_end = [], [], []
    while mf6.get_current_time() < mf6.get_end_time():
        dt = mf6.get_time_step()
        mf6.prepare_time_step(dt)
        t_start = mf6.get_current_time() - mf6.get_time_step()
        operating = t_start >= 1.0 - 1e-9                              # the 180 daily steps of period 2
        if operating:
            if hs_end:                                                 # from day 2 on: head at the end of the previous day
                h = hs_end[-1]
                if h < H_LOW:
                    rate = 0.8 * rate
                elif h > H_HIGH:
                    rate = min(1.1 * rate, Q_NOM)
            qw[0] = -rate
            rates.append(rate)
        mf6.prepare_solve()
        conv = False
        for _ in range(500):
            conv = mf6.solve()
            if conv:
                break
        assert conv, "time step did not converge"
        mf6.finalize_solve()
        mf6.finalize_time_step()
        if operating:
            hs_end.append(float(head[ks]))
            hw_end.append(float(head[kw_]))
    mf6.finalize()
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc"))
    vol = 0.0
    for rec, t in zip(cbc.get_data(text="WEL"), cbc.get_times()):
        if t > 1.0 + 1e-9:
            vol += -float(rec["q"].sum()) * 1.0                        # daily steps
    ans = {"volume_pumped_180d_m3": vol, "sentinel_head_day180_m": hs_end[-1]}
    # how close each decision was to a threshold (the rule is discrete: a flipped decision changes both keys)
    margins = [min(abs(h - H_LOW), abs(h - H_HIGH)) for h in hs_end[:-1]]
    kmin = int(np.argmin(margins))
    info = {"volume_from_api_rates_m3": float(sum(rates)), "rate_day180_m3_per_d": rates[-1],
            "n_cuts": int(sum(1 for a, b in zip(rates[:-1], rates[1:]) if b < a)),
            "n_raises": int(sum(1 for a, b in zip(rates[:-1], rates[1:]) if b > a)),
            "closest_decision_margin_m": float(margins[kmin]), "closest_decision_day": kmin + 1,
            "sentinel_head_that_day_m": hs_end[kmin], "min_well_cell_head_m": float(min(hw_end)),
            "min_sentinel_head_m": float(min(hs_end)), "rates_m3_per_d": rates, "sentinel_heads_m": hs_end}
    return ans, info


if __name__ == "__main__":
    t0 = time.time()
    ans, info = run(os.path.join(HERE, "ws_fixed"))
    info["runtime_s"] = round(time.time() - t0, 1)
    print(json.dumps(ans, indent=1))
    print(json.dumps({k: v for k, v in info.items() if not isinstance(v, list)}, indent=1))
    with open(os.path.join(HERE, "answer_fixed.json"), "w") as f:
        json.dump(ans, f, indent=1)
