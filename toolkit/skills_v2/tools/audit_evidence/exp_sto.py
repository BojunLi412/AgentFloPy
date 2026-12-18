"""Evidence: STO defaults (audit rules sto-iconvert, sto-steady, sto-ss-magnitude).

Model A (water table): 1 layer, top 20 m, bottom 0, h0 = 15 m, K = 10 m/d, Sy = 0.2, Ss = 1e-5 1/m, 41 x 41 cells of
25 m, CHD 15 m on the outer ring, a well of -500 m3/d in the centre, 30 d (30 steps). Drawdown at r = 100 m.
  ok            NPF icelltype 1, STO iconvert 1, TRANSIENT
  iconvert0     NPF icelltype 1, STO iconvert omitted (flopy/MF6 default 0)
  icelltype0    NPF icelltype 0, STO iconvert 1
  no_period     STO with ss/sy but no PERIOD block (no transient= / steady_state= in flopy): MF6 runs TRANSIENT
  steady_state  STO with 'PERIOD 1 STEADY-STATE'
  p2_transient  2 periods, STO with only 'PERIOD 2 TRANSIENT' (flopy transient={1: True}): period 1 is TRANSIENT too
  transient_false flopy transient={0: False}: an EMPTY 'PERIOD 1' block -> still TRANSIENT (not steady)
  steady_false  flopy steady_state={0: False}: also an empty block -> TRANSIENT
  no_sto        no STO package at all
Model B (Theis): confined 25 m, K = 18.288 m/d, S = 3e-4, Q = -1908 m3/d (350 gpm), 10 d; drawdown at r = 85 m vs
Theis, with S entered three ways: ss = S/b, ss = S (the storativity typed as Ss), STORAGECOEFFICIENT ss = S.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np
from scipy.special import exp1

from _common import DEFAULT_EXE, DEFAULT_WORK, fresh, last, rnd, run, save, heads


def model_a(ws, exe, icelltype=1, iconvert=1, period="transient", sto=True):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    nper = 2 if period == "p2_transient" else 1
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=nper, perioddata=[(30.0, 30, 1.0)] * nper)
    flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_maximum=200, inner_maximum=300)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    n, d = 41, 25.0
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icelltype, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=15.0)
    if sto:
        kw = dict(ss=1e-5, sy=0.2)
        if iconvert is not None:
            kw["iconvert"] = iconvert
        if period == "transient":
            kw["transient"] = {0: True}
        elif period == "steady":
            kw["steady_state"] = {0: True}
        elif period == "p2_transient":                                 # only 'BEGIN PERIOD 2 / TRANSIENT'
            kw["transient"] = {1: True}
        elif period == "transient_false":                              # flopy writes an EMPTY PERIOD 1 block
            kw["transient"] = {0: False}
        elif period == "steady_false":
            kw["steady_state"] = {0: False}
        flopy.mf6.ModflowGwfsto(gwf, **kw)
    ring = [(0, i, j) for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[c, 15.0] for c in ring])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, n // 2, n // 2), -500.0]])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    return sim


def model_b(ws, exe, ss, storagecoefficient=False):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    nstp = 60
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(10.0, nstp, 1.08)])
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-8, inner_dvclose=1e-9)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    # telescoping grid: 5 m around the well, growing by 1.2 to ~10 km
    core = [5.0] * 41
    grow = [5.0 * 1.2 ** k for k in range(1, 30)]
    delr = grow[::-1] + core + grow
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=len(delr), ncol=len(delr), delr=delr, delc=delr, top=25.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=18.288)
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=ss, storagecoefficient=storagecoefficient, transient={0: True})
    c = len(delr) // 2
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, c, c), -1907.6]])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    edges = np.cumsum([0.0] + delr)
    xc = 0.5 * (edges[:-1] + edges[1:]) - 0.5 * edges[-1]
    return sim, c, xc


def theis(q, t_, s, r, t):
    u = r * r * s / (4 * t_ * t)
    return q / (4 * np.pi * t_) * exp1(u)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=DEFAULT_EXE)
    ap.add_argument("--work", type=Path, default=DEFAULT_WORK)
    a = ap.parse_args(argv)
    res = {}
    cases = {"ok": {}, "iconvert0": dict(iconvert=None), "icelltype0": dict(icelltype=0),
             "no_period": dict(period=None), "steady_state": dict(period="steady"), "no_sto": dict(sto=False),
             "p2_transient": dict(period="p2_transient"), "transient_false": dict(period="transient_false"),
             "steady_false": dict(period="steady_false")}
    for name, kw in cases.items():
        ws = fresh(a.work / "sto" / f"a_{name}")
        run(model_a(ws, a.exe, **kw))
        sf = ws / "gwf.sto"
        blk = [l.strip() for l in sf.read_text().splitlines() if "PERIOD" in l.upper() or
               l.strip().upper() in ("TRANSIENT", "STEADY-STATE")] if sf.exists() else []
        hf = heads(ws, "gwf")
        t = hf.get_times()
        h1 = hf.get_data(totim=t[0])[0, 20, 24]                       # r = 100 m, after day 1
        h30 = hf.get_data(totim=t[29])[0, 20, 24]
        hw = hf.get_data(totim=t[29])[0, 20, 20]
        res[f"A_{name}"] = rnd({"dd_r100_day1": 15.0 - h1, "dd_r100_day30": 15.0 - h30, "dd_wellcell_day30": 15.0 - hw,
                                "sto_period_lines": blk})
        print(name, res[f"A_{name}"])
    S, b = 3e-4, 25.0
    for name, (ss, sc) in {"ss_S_over_b": (S / b, False), "ss_equals_S": (S, False),
                           "storagecoefficient_S": (S, True)}.items():
        ws = fresh(a.work / "sto" / f"b_{name}")
        sim, c, xc = model_b(ws, a.exe, ss, sc)
        run(sim)
        hf = heads(ws, "gwf")
        j = int(np.argmin(np.abs(xc - 85.0)))
        out = {"r_m": float(xc[j] - xc[c])}
        for td in (1.0, 10.0):
            tt = min(hf.get_times(), key=lambda x: abs(x - td))
            s_sim = 50.0 - hf.get_data(totim=tt)[0, c, j]
            out[f"s_{int(td)}d"] = s_sim
            out[f"theis_{int(td)}d"] = theis(1907.6, 18.288 * b, S, xc[j] - xc[c], tt)
        res[f"B_{name}"] = rnd(out)
        print(name, res[f"B_{name}"])
    save("sto", res)
    return res


if __name__ == "__main__":
    main()
