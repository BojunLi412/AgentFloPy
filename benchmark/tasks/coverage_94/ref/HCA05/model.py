"""HCA05 reference: make the delivered steady Kessel plain model transient (2019-2021, monthly), fit specific yield and
the recharge fraction to monthly heads, predict the head at OW-2 at the end of a dry 2022.

The delivered model is loaded from inputs/HCA05/model and edited. The pumping record is labelled m3/d but holds L/s
(hidden data problem); the reference converts it as L/s.
Usage:  python model.py -> answer.json ;  solve(variant=...) is used by verify.py and traps/run_traps.py
"""
from __future__ import annotations

import calendar
import json
import sys
import time
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calib_util import MF6, Fitter, clean_binaries, identifiability, read_obs, run_mf6, workspace  # noqa: E402

INP = HERE.parents[1] / "inputs" / "HCA05"
LPS = 86.4
OBS = {"OW-1": (8, 14), "OW-2": (13, 20), "OW-3": (18, 25), "OW-4": (12, 28)}       # row, column (1-based) as stated
WELL_ORDER = ["W1", "W2", "W3"]
NSTP = 3                                    # time steps per month
SS = 1.0e-6                                 # specific storage, 1/m (stated)
TOTALS_STATED = {2019: 1.141e6, 2020: 1.310e6, 2021: 1.378e6}    # metered wellfield abstraction, m3 (in the request)
NAMES = ["specific_yield", "recharge_fraction"]
LO, HI, START = [0.02, 0.05], [0.35, 0.50], [0.20, 0.30]
TOL = {"phi_min_m2": ("rel", 0.03), "specific_yield": ("rel", 0.02), "recharge_fraction": ("rel", 0.02),
       "head_ow2_end_2022_m": ("abs", 0.03)}


def load_inputs():
    pr = np.genfromtxt(INP / "precipitation.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    pu = np.genfromtxt(INP / "pumping.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    hd = np.genfromtxt(INP / "heads_2019_2021.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    assert len(pr) == 36 and len(pu) == 36 and len(hd) == 36 and list(pr["month"]) == list(pu["month"])
    ym = [tuple(int(v) for v in s.split("-")) for s in pr["month"]]
    days = np.array([calendar.monthrange(y, m)[1] for y, m in ym])
    assert days.sum() == 1096                                  # 2020 is a leap year
    P = pr["precip_mm"].astype(float)
    Q = np.column_stack([pu[f"{w}_m3_per_d"] for w in WELL_ORDER]).astype(float)   # labelled m3/d, really L/s
    for y, tot in TOTALS_STATED.items():                       # the L/s reading reproduces the metered totals
        sel = np.array([yy == y for yy, _ in ym])
        v = (Q[sel].sum(axis=1) * LPS * days[sel]).sum()
        assert abs(v / tot - 1) < 2e-3, (y, v, tot)
    H = np.column_stack([hd[f"{n.replace('-', '')}_head_m"] for n in OBS]).astype(float)
    return ym, days, P, Q, H


def forward(p, tag="run", scenario=False, variant=None, nstp=NSTP):
    """Transient run: period 1 steady state with the delivered average stresses, then 36 monthly periods (48 with the
    2022 scenario). Returns head at each observation well at the end of every month."""
    sy, frac = p
    ym, days, P, Q, _ = load_inputs()
    if variant == "pumping_as_labelled":
        qm3d = Q.copy()                                    # trap: the file label (m3/d) taken at face value
    else:
        qm3d = Q * LPS
    if variant == "uniform_months":
        days = np.full(len(days), 30.0)                   # trap: every month 30 days long
    if scenario:                                           # 2022: 60 % of the 2021 precipitation, 2021 pumping + 15 %
        P = np.concatenate([P, 0.6 * P[24:36]])
        qm3d = np.vstack([qm3d, 1.15 * qm3d[24:36]])
        d22 = np.array([calendar.monthrange(2022, m)[1] for m in range(1, 13)], float)
        days = np.concatenate([days, np.full(12, 30.0) if variant == "uniform_months" else d22])
    nmon = len(P)
    ws = workspace(tag, HERE)
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(str(ws))
    gwf = sim.get_model("kp")
    first_steady = variant != "start_from_delivered_ic"
    perioddata = ([(1.0, 1, 1.0)] if first_steady else []) + [(float(d), nstp, 1.0) for d in days]
    nper = len(perioddata)
    off = 1 if first_steady else 0
    sim.tdis.nper = nper
    sim.tdis.perioddata = perioddata
    iconv = 0 if variant == "iconvert_default" else 1
    if first_steady:
        kw = {"steady_state": {0: True}, "transient": {1: True}}
        if variant == "steady_persists":
            kw = {"steady_state": {0: True}}               # trap: no TRANSIENT keyword for period 2
    else:
        kw = {"transient": {0: True}}
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconv, ss=SS, sy=sy, **kw)
    rch0 = gwf.rcha.recharge.get_data()[0].copy()          # delivered average recharge (period 1, steady)
    rch = {0: rch0} if first_steady else {}
    wel0 = gwf.wel.stress_period_data.get_data()[0]
    wel = {0: wel0} if first_steady else {}
    for i in range(nmon):
        rate = frac * P[i] / 1000.0 / days[i]
        if variant == "mm_per_month_as_mm_per_day":
            rate = frac * P[i] / 1000.0
        rch[i + off] = np.full_like(rch0, rate)
        w = wel0.copy()
        for j, name in enumerate(WELL_ORDER):
            w["q"][[str(b).lower() == name.lower() for b in w["boundname"]]] = -qm3d[i, j]
        wel[i + off] = w
    gwf.rcha.recharge = rch
    gwf.wel.stress_period_data = wel
    cont = [(n.replace("-", ""), "HEAD", (0, r - 1, c - 1)) for n, (r, c) in OBS.items()]
    flopy.mf6.ModflowUtlobs(gwf, continuous={"kp.obs.csv": cont}, digits=14)
    gwf.oc.saverecord = {0: [("HEAD", "LAST")]}
    sim.write_simulation(silent=True)
    run_mf6(ws)
    o = read_obs(ws / "kp.obs.csv")
    ends = off + np.arange(1, nmon + 1) * nstp - 1          # index of the last time step of every month
    if variant == "rows_misindexed":                        # trap: the row of the steady period not skipped
        ends = np.arange(1, nmon + 1) * nstp - 1
    out = {"time": o["TIME"][ends]}
    for n in OBS:
        out[n] = o[n.replace("-", "")][ends]
        out[n + "_ss"] = o[n.replace("-", "")][0]
    return out


def make_resid(variant=None, tag="cal", **kw):
    ym, days, P, Q, H = load_inputs()

    def resid(p):
        s = forward(p, tag=tag, variant=variant, **kw)
        return np.concatenate([H[:, j] - s[n][:36] for j, n in enumerate(OBS)])

    return resid, H.size


def solve(variant=None, start=None, method="lsq", tag=None, verbose=False, **kw):
    tag = tag or (variant or "ref")
    resid, nobs = make_resid(variant=variant, tag=tag, **kw)
    fit = Fitter(resid, NAMES, LO, HI)
    res = fit.lsq(start or START) if method == "lsq" else fit.nelder_mead(start or START)
    p = [res["p"][n] for n in NAMES]
    pred = forward(p, tag=tag, scenario=True, variant=variant, **kw)
    ans = {"phi_min_m2": res["phi"], "specific_yield": p[0], "recharge_fraction": p[1],
           "head_ow2_end_2022_m": float(pred["OW-2"][-1])}
    extra = {"nfev": fit.nfev, "nobs": nobs, "head_ow2_end_2021_m": float(pred["OW-2"][35]),
             "head_ow2_steady_m": float(pred["OW-2_ss"]), "min_head_ow2_2022_m": float(pred["OW-2"][36:].min())}
    if method == "lsq":
        extra["ident"] = identifiability(res["jac"], res["phi"], nobs)
    if verbose:
        print(json.dumps({"answer": ans, "extra": extra}, indent=1))
    return ans, extra


if __name__ == "__main__":
    t0 = time.time()
    ans, extra = solve(verbose=True)
    out = {k: float(f"{v:.6g}") for k, v in ans.items()}
    out.update({"verified": True, "issues": ["pumping.csv is labelled m3/d but the values are L/s (only then do they "
                                             "reproduce the metered yearly totals); converted with 86.4"]})
    (HERE / "answer.json").write_text(json.dumps(out, indent=1))
    clean_binaries(HERE / "ws")
    print(f"runtime_s {time.time() - t0:.1f}")
