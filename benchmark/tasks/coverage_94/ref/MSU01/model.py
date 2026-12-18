"""MSU01 reference: scaled sensitivities of drawdown and river depletion for well PW-3 (Harlow valley).

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Writes answer.json next to this file. MF6 work files go to a temporary folder.

Everything in SI: metres, days. The request gives the pumping rate in L/s and several K values in m/s.
"""
from __future__ import annotations

import json
import shutil
import sys
import tempfile
import time
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent

# ---- base parameters (as stated in the request), SI m and d
BASE = dict(
    k_channel=6.0e-4 * 86400.0,   # gravel in the buried channel, 6e-4 m/s
    kv_aquitard=2.0e-8 * 86400.0, # silty clay, vertical, 2e-8 m/s
    sy_sand=0.18,
    ss_gravel=5.0e-6,
    c_riv=0.05 * 50.0 * 12.0 / 0.5,   # bed K 0.05 m/d * 50 m * 12 m / 0.5 m = 60 m2/d per 50 m river cell
)
K_SAND, KV_SAND = 25.0, 2.5
K_OUT = 6.0e-5 * 86400.0           # gravel outside the channel
SS_SAND, SS_CLAY = 1.0e-5, 1.0e-5
KH_CLAY_FACTOR = 1.0               # aquitard isotropic
RECH = 0.220 / 365.0               # 220 mm/yr, year of 365 d
Q_LS = 35.0
TOP, BOTS = 70.0, [40.0, 34.0, 14.0]
RIV_STAGE, RIV_BOT = 55.0, 53.0
LX, LY = 6000.0, 4000.0
PW_XY = (2975.0, 2825.0)           # row 24, column 60 on the 50 m grid
OW_XY = (3475.0, 2225.0)           # row 36, column 70
RIV_Y = 2025.0                     # river along row 40 (y 2000-2050)
D0 = 50.0                          # cell size of the requested grid
CH_Y = (1400.0, 2600.0)            # channel: rows 29-52
T_PUMP, NSTP, TSMULT = 180.0, 30, 1.15


def simulate(par: dict, *, refine: int = 1, nstp_mult: int = 1, iconvert_top: int = 1, q_m3d: float | None = None,
             closure: str = "tight", newton: bool = False, strt: float = RIV_STAGE + 1.0, keep: str | None = None) -> dict:
    """One forward run. Returns drawdown at OW-7 [m] and river depletion [L/s] at the end of pumping."""
    d = D0 / refine
    nrow, ncol = int(LY / d), int(LX / d)
    yc = LY - (np.arange(nrow) + 0.5) * d
    xc = (np.arange(ncol) + 0.5) * d
    q = Q_LS * 86.4 if q_m3d is None else q_m3d
    ws = Path(keep) if keep else Path(tempfile.mkdtemp(prefix="msu01_"))
    sim = flopy.mf6.MFSimulation(sim_name="msu01", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=2,
                          perioddata=[(1.0, 1, 1.0), (T_PUMP, NSTP * nstp_mult, TSMULT ** (1.0 / nstp_mult))])
    if closure == "tight":
        flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=[1e-7, "STRICT"],
                             outer_maximum=200, inner_maximum=500, linear_acceleration="BICGSTAB" if newton else "CG")
    elif closure == "loose":      # a closure that looks reasonable for heads (0.1 mm) but not for 1 % differences
        flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-4, inner_dvclose=1e-4, rcloserecord=[1e-2, "STRICT"],
                             outer_maximum=200, inner_maximum=500, linear_acceleration="BICGSTAB")
    else:  # MF6 defaults
        flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON" if newton else None)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nrow, ncol=ncol, delr=d, delc=d, top=TOP, botm=BOTS)
    in_ch = (yc > CH_Y[0]) & (yc < CH_Y[1])
    k3 = np.where(in_ch[:, None], par["k_channel"], K_OUT) * np.ones((nrow, ncol))
    k = [K_SAND, par["kv_aquitard"] * KH_CLAY_FACTOR, k3]
    k33 = [KV_SAND, par["kv_aquitard"], k3]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=k, k33=k33, save_flows=True)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[iconvert_top, 0, 0], ss=[SS_SAND, SS_CLAY, par["ss_gravel"]],
                            sy=[par["sy_sand"], 0.0, 0.0], steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RECH)
    irow_r = int(np.argmin(np.abs(yc - RIV_Y)))
    rows_r = np.where(np.abs(yc - RIV_Y) < D0 / 2)[0]        # all fine rows inside the 50 m river row
    c_cell = par["c_riv"] * (d / D0) / len(rows_r)        # conductance per unit river length is kept
    riv = [((0, int(i), j), RIV_STAGE, c_cell, RIV_BOT) for i in rows_r for j in range(ncol)]
    assert abs(sum(r[2] for r in riv) - par["c_riv"] * 120) < 1e-6 * par["c_riv"] * 120
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv, save_flows=True)
    ipw, jpw = int(np.argmin(np.abs(yc - PW_XY[1]))), int(np.argmin(np.abs(xc - PW_XY[0])))
    iow, jow = int(np.argmin(np.abs(yc - OW_XY[1]))), int(np.argmin(np.abs(xc - OW_XY[0])))
    if refine == 1:
        assert (nrow, ncol) == (80, 120) and (ipw + 1, jpw + 1) == (24, 60) and (iow + 1, jow + 1) == (36, 70) and irow_r + 1 == 40
        assert in_ch.sum() == 24 and np.where(in_ch)[0][0] + 1 == 29 and np.where(in_ch)[0][-1] + 1 == 52
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [((2, ipw, jpw), -q)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    hds = flopy.utils.HeadFile(ws / "gwf.hds")
    h0 = hds.get_data(kstpkper=(0, 0))
    h1 = hds.get_data(kstpkper=(NSTP * nstp_mult - 1, 1))
    cbc = flopy.utils.CellBudgetFile(ws / "gwf.cbc")
    r0 = cbc.get_data(text="RIV", kstpkper=(0, 0))[0]["q"].sum()
    r1 = cbc.get_data(text="RIV", kstpkper=(NSTP * nstp_mult - 1, 1))[0]["q"].sum()
    sto = sum(a.sum() for a in cbc.get_data(text="STO-SS", kstpkper=(NSTP * nstp_mult - 1, 1)))
    if any(b"STO-SY" in t for t in cbc.get_unique_record_names()):   # absent when no cell is convertible
        sto += sum(a.sum() for a in cbc.get_data(text="STO-SY", kstpkper=(NSTP * nstp_mult - 1, 1)))
    out = dict(drawdown=float(h0[2, iow, jow] - h1[2, iow, jow]),
               depletion=float((r1 - r0) / 86.4),     # RIV q is positive into the aquifer; depletion = loss of discharge
               h0_ow=float(h0[2, iow, jow]), h1_ow=float(h1[2, iow, jow]),
               riv0=float(r0), riv1=float(r1), sto_release=float(sto), q=q,
               min_h_l3=float(h1[2].min()), top_l3=BOTS[1], h1_l1_min=float(h1[0].min()), h0_l1_max=float(h0[0].max()))
    hds.close(); cbc.close()
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return out


PARS = ["k_channel", "kv_aquitard", "sy_sand", "ss_gravel", "c_riv"]


def sensitivities(frac: float = 0.01, **kw) -> dict:
    """Scaled sensitivity css = (y(p*(1+frac)) - y(p)) / frac, each perturbed run against its own steady state."""
    base = simulate(BASE, **kw)
    res = {"base": base}
    for p in PARS:
        par = dict(BASE); par[p] = BASE[p] * (1.0 + frac)
        r = simulate(par, **kw)
        res[p] = dict(dd=(r["drawdown"] - base["drawdown"]) / frac, depl=(r["depletion"] - base["depletion"]) / frac, run=r)
    return res


def answer_from(res: dict) -> dict:
    return {
        "drawdown_ow7_m": res["base"]["drawdown"],
        "depletion_Ls": res["base"]["depletion"],
        "css_drawdown_kchannel_m": res["k_channel"]["dd"],
        "css_drawdown_kvaquitard_m": res["kv_aquitard"]["dd"],
        "css_depletion_sy_Ls": res["sy_sand"]["depl"],
        "css_depletion_criv_Ls": res["c_riv"]["depl"],
    }


if __name__ == "__main__":
    t0 = time.time()
    res = sensitivities()
    ans = answer_from(res)
    b = res["base"]
    # physical consistency: layer 3 stays confined, layer 1 stays partly saturated below its top
    assert b["min_h_l3"] > b["top_l3"], "layer 3 would become unconfined"
    assert BOTS[0] < b["h1_l1_min"] and b["h0_l1_max"] < TOP
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    print(json.dumps(ans, indent=1))
    print({p: (round(res[p]["dd"], 5), round(res[p]["depl"], 5)) for p in PARS})
    print("base", {k: round(v, 4) for k, v in b.items()})
    print("runtime_s", round(time.time() - t0, 1))
