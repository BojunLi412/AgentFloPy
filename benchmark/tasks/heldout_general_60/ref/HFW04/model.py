"""HFW04 reference: transient streamflow depletion by an irrigation well during a dry season with natural
baseflow recession; time at which depletion at a mid-stream gauge first reaches 40 % of the pumping rate.

Grid (prescribed): 2 layers, 60 x 60 cells of 50 m.  Layer 1 30-12 m alluvial sand (unconfined, Kh 8, Kv 0.8 m/d,
Sy 0.15, Ss 1e-5 1/m); layer 2 12-0 m gravel (Kh 60, Kv 6 m/d, Ss 2e-6 1/m, confined).  All edges no-flow.
Stream (SFR): layer-1 cells of column 21 (x centre 1025 m), 60 reaches of 50 m flowing north -> south,
width 10 m, Manning n 0.03, gradient 0.0015, streambed top 25.0 m at the first reach centre decreasing
0.075 m per reach, streambed 0.5 m thick with K 0.5 m/d; upstream inflow 0.5 m3/s.
Period 1: steady state, recharge 350 mm/yr (wet-season equilibrium).  Period 2: 150 d transient, no recharge,
well on (MAW in layer 2 at row 31, column 27 -> 300 m east of the stream; r = 0.2 m; 25 L/s), 300 steps x1.0075.
Depletion(t) = Qgauge(no pumping run, t) - Qgauge(pumping run, t); gauge = flow leaving reach 40 (y = 1000 m).

Variants: iconvert0, naive_depletion (Q(0) - Q(t) in the pumping run), outlet_gauge (depletion at the model
outlet), recharge_persists (no period-2 RCH block), rhk_is_leakance (extra: K/b entered as streambed K)
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
RUNROOT = Path(os.environ.get("FW_RUNROOT", "/opt/agentflopy/scratch/bench4_flow_runs"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

N, D = 60, 50.0
TOPS = [30.0, 12.0, 0.0]
KH, KV = [8.0, 60.0], [0.8, 6.0]
SY, SS = 0.15, [1e-5, 2e-6]
JS = 20                         # stream column (0-based) -> x centre 1025 m
RTP0, DZ = 25.0, 0.075
WID, MANN, GRD, KBED, TBED = 10.0, 0.03, 0.0015, 0.5, 0.5
QIN = 0.5 * 86400.0
RCH = 0.350 / 365.0
IW, JW = 30, 26                 # well cell (0-based): y = 1475, x = 1325
IG = 39                         # gauge at the downstream end of reach 40 (y = 1000 m)
QW = 25.0e-3 * 86400.0
TP, NSTP, TSM = 150.0, 300, 1.0075
FRAC = 0.40


def run(variant="reference", pumping=True, nstp=NSTP, tsm=TSM):
    tag = f"{variant}_{'pump' if pumping else 'nopump'}_{nstp}"
    ws = RUNROOT / "HFW04" / tag
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="hfw04", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (TP, nstp, tsm)], time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=300, inner_maximum=300)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="hfw04", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=N, ncol=N, delr=D, delc=D, top=TOPS[0], botm=TOPS[1:],
                            length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=KH, k33=KV)
    iconv = [0, 0] if variant == "iconvert0" else [1, 0]
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconv, ss=SS, sy=SY, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfic(gwf, strt=26.0)
    rch = {0: [[(0, i, j), RCH] for i in range(N) for j in range(N)]}
    if variant != "recharge_persists":
        rch[1] = []
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch)
    pkd, cnd = [], []
    kbed = KBED / TBED if variant == "rhk_is_leakance" else KBED
    for n in range(N):
        ncon = (n > 0) + (n < N - 1)
        pkd.append([n, (0, n, JS), D, WID, GRD, RTP0 - DZ * n, TBED, kbed, MANN, ncon, 1.0, 0])
        c = [n]
        if n > 0:
            c.append(n - 1)
        if n < N - 1:
            c.append(-(n + 1))
        cnd.append(c)
    tconv = None if variant == "no_timeconv" else 86400.0
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=N, packagedata=pkd, connectiondata=cnd,
                            perioddata={0: [[0, "inflow", QIN]]}, time_conversion=tconv,
                            budget_filerecord="hfw04.sfr.cbc", save_flows=True)
    qw = -QW if pumping else 0.0
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=[[0, 0.2, TOPS[2], 20.0, "THIEM", 1]],
                            connectiondata=[[0, 0, (1, IW, JW), TOPS[1], TOPS[2], 0.0, 0.0]],
                            perioddata={0: [[0, "rate", 0.0]], 1: [[0, "rate", qw]]})
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="hfw04.cbc", head_filerecord="hfw04.hds",
                           saverecord=[("BUDGET", "ALL"), ("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, tag
    sb = flopy.utils.CellBudgetFile(str(ws / "hfw04.sfr.cbc"))
    times = np.array(sb.get_times())
    qout = np.array([-float(r["q"].sum()) for r in sb.get_data(text="EXT-OUTFLOW")])
    # flow leaving reach IG (0-based) towards reach IG+1, from the SFR FLOW-JA-FACE records
    qg = []
    for r in sb.get_data(text="FLOW-JA-FACE"):
        m = (r["node"] == IG + 1) & (r["node2"] == IG + 2)
        qg.append(-float(r["q"][m][0]))
    qg = np.array(qg)
    if variant == "outlet_gauge":
        qg = qout
    h = gwf.output.head().get_data()
    res = {"times": times.tolist(), "qgauge": qg.tolist(), "h1min_end": float(h[0].min()),
           "h1_well_end": float(h[0, IW, JW])}
    for f in list(ws.glob("*.hds")) + list(ws.glob("*.cbc")):
        f.unlink()
    return res


def t_cross(t, y, thr):
    """first time y(t) >= thr, linear interpolation between output times (t[0] = start of pumping, y = 0)."""
    for k in range(1, len(t)):
        if y[k] >= thr:
            return float(t[k - 1] + (thr - y[k - 1]) * (t[k] - t[k - 1]) / (y[k] - y[k - 1]))
    return float("nan")


def answer(variant="reference", nstp=NSTP, tsm=TSM):
    a = run(variant, True, nstp, tsm)
    b = run(variant, False, nstp, tsm)
    t = np.array(a["times"]) - 1.0                 # time since pumping started (period 2 starts at t = 1 d)
    qa, qb = np.array(a["qgauge"]), np.array(b["qgauge"])
    if variant == "naive_depletion":
        dep = qa[0] - qa                            # baseline = steady-state flow before pumping
    else:
        dep = qb - qa
    dep[0] = 0.0
    return {"t_depletion_40pct_d": t_cross(t, dep, FRAC * QW),
            "depletion_150d_L_per_s": float(dep[-1] / 86.4),
            "q_gauge_150d_m3_per_s": float(qa[-1] / 86400.0),
            "q_gauge_steady_m3_per_s": float(qa[0] / 86400.0),
            "h1min_end": a["h1min_end"], "h1_well_end": a["h1_well_end"]}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    ap.add_argument("--nstp", type=int, default=NSTP)
    ap.add_argument("--tsm", type=float, default=TSM)
    a = ap.parse_args()
    res = answer(a.variant, a.nstp, a.tsm)
    print(json.dumps(res, indent=1))
    if a.variant == "reference" and a.nstp == NSTP:
        (HERE / "answer.json").write_text(json.dumps(
            {k: res[k] for k in ("t_depletion_40pct_d", "depletion_150d_L_per_s", "q_gauge_150d_m3_per_s")}, indent=1))
