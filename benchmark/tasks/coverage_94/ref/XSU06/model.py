"""XSU06 reference: Alder Creek basin, low flow at the gauge, drawdown at Hollins and lake outflow at the end of a
two-year drought with the new wellfield, over 30 parameter sets; plus the proof that no wellfield rate meets the
low-flow reliability target (the target is already missed without the wellfield).

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
The delivered model (inputs/XSU06/model) is loaded with flopy, edited and run in a temporary folder.
"""
from __future__ import annotations

import csv
import json
import shutil
import tempfile
import time
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "XSU06"

NEW_WELLS = [(3, 21, 26), (3, 23, 23), (3, 25, 27)]     # layer, row, column (1-based), equal shares of the wellfield rate
Q_PLAN_LS = 45.0
HOLLINS = (1, 23, 28)                                   # layer, row, column (1-based)
GAUGE_REACH = 34                                        # main-stem reach number (1-based)
DROUGHT_RCH, DROUGHT_INFLOW = 0.35, 0.30
NPER_DROUGHT, PERLEN, NSTP = 24, 30.0, 3
K_TILL_H = 0.05                                         # horizontal K of the till in the delivered model (m/d)
Q_MIN_LS = 108.0                                        # licence low-flow limit at the gauge
P_TARGET = 0.05


def read_sets():
    with open(INP / "parameter_sets.csv") as f:
        return [{k: float(v) for k, v in r.items() if k != "set"} for r in csv.DictReader(f)]


def simulate(p: dict, q_new_ls: float = Q_PLAN_LS, *, fix_iconvert: bool = True, k33_mode: str = "ratio",
             wel_mode: str = "append", sbk_factor: float = 86400.0, lps: float = 86.4, nstp_mult: int = 1,
             closure: str = "tight", drought: bool = True, keep: str | None = None) -> dict:
    ws = Path(keep) if keep else Path(tempfile.mkdtemp(prefix="xsu06_"))
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(str(ws))
    gwf = sim.get_model("alder")
    nper = 1 + NPER_DROUGHT
    sim.tdis.nper = nper
    sim.tdis.perioddata = [(1.0, 1, 1.0)] + [(PERLEN, NSTP * nstp_mult, 1.0)] * NPER_DROUGHT
    if closure == "tight":
        ims = sim.get_package("ims")
        ims.outer_dvclose = 1e-7
        ims.inner_dvclose = 1e-8
        ims.rcloserecord = [1e-4, "STRICT"]
        ims.outer_maximum = 500
        ims.inner_maximum = 500
    # --- NPF: multipliers on layers 1 and 3; the delivered package uses K33OVERK, so k33 holds Kv/Kh ratios
    k = gwf.npf.k.array.copy()
    k[0] *= p["k_mult_layer1"]
    k[2] *= p["k_mult_layer3"]
    gwf.npf.k = k
    k33 = gwf.npf.k33.array.copy()
    assert gwf.npf.k33overk.get_data() and np.allclose(k[1], K_TILL_H)
    if k33_mode == "ratio":
        k33[1] = p["kv_till_m_per_d"] / K_TILL_H
    elif k33_mode == "absolute":      # trap: the Kv value written into k33 while K33OVERK is still active
        k33[1] = p["kv_till_m_per_d"]
    gwf.npf.k33 = k33
    # --- STO: the delivered package has ICONVERT 0 everywhere (steady-state model); layer 1 is unconfined
    sy = gwf.sto.sy.array.copy()
    sy[0] = p["sy_layer1"]
    gwf.sto.sy = sy
    if fix_iconvert:
        ic = np.zeros(k.shape, dtype=int)
        ic[0] = 1
        gwf.sto.iconvert = ic
    gwf.sto.steady_state = {0: True}
    gwf.sto.transient = {1: True}
    # --- recharge
    r0 = gwf.rcha.recharge.get_data(0).copy() * p["recharge_mult"]
    gwf.rcha.recharge = {0: r0, 1: r0 * (DROUGHT_RCH if drought else 1.0)}
    # --- SFR: streambed K of every reach, headwater inflows in the drought
    pk = gwf.sfr.packagedata.get_data()
    pk["rhk"] = p["streambed_k_m_per_s"] * sbk_factor
    gwf.sfr.packagedata = pk
    sp0 = gwf.sfr.perioddata.get_data(0)
    inflow = [(int(r[0]), "INFLOW", float(r[2])) for r in sp0]
    assert len(inflow) == 2
    fac = DROUGHT_INFLOW if drought else 1.0
    gwf.sfr.perioddata = {0: inflow, 1: [(i, "INFLOW", q * fac) for i, _, q in inflow]}
    gwf.sfr.obs.initialize(filename="alder.sfr.obs", digits=12,
                           continuous={"gauge.csv": [("gauge", "downstream-flow", (GAUGE_REACH - 1,)),
                                                     ("gauge_in", "upstream-flow", (GAUGE_REACH - 1,)),
                                                     ("gauge_leak", "sfr", (GAUGE_REACH - 1,)),
                                                     ("outlet", "ext-outflow", (35,))]})
    # --- WEL: existing wells keep pumping; the wellfield starts with the drought
    w0 = gwf.wel.stress_period_data.get_data(0)
    existing = [(tuple(r["cellid"]), float(r["q"]), r["boundname"]) for r in w0]
    assert len(existing) == 7 and abs(sum(e[1] for e in existing) + 6800.0) < 1e-6
    qn = -q_new_ls * lps / len(NEW_WELLS)
    new = [((l - 1, r - 1, c - 1), qn, f"NEW-{i + 1}") for i, (l, r, c) in enumerate(NEW_WELLS)]
    if q_new_ls > 0:
        gwf.wel.maxbound = len(existing) + len(new)
        gwf.wel.stress_period_data = {0: existing, 1: (existing + new) if wel_mode == "append" else new}
    gwf.oc.saverecord = {0: [("HEAD", "LAST"), ("BUDGET", "LAST")], 1: [("HEAD", "LAST"), ("BUDGET", "LAST")]}
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, "\n".join(buf[-20:])
    hds = flopy.utils.HeadFile(ws / "alder.hds")
    last = (NSTP * nstp_mult - 1, nper - 1)
    h0 = hds.get_data(kstpkper=(0, 0))
    h1 = hds.get_data(kstpkper=last)
    hl, hr, hc = HOLLINS[0] - 1, HOLLINS[1] - 1, HOLLINS[2] - 1
    g = np.genfromtxt(ws / "gauge.csv", delimiter=",", names=True)
    cbc = flopy.utils.CellBudgetFile(ws / "alder.cbc")
    lake0 = -cbc.get_data(text="GHB", kstpkper=(0, 0))[0]["q"].sum()
    lake1 = -cbc.get_data(text="GHB", kstpkper=last)[0]["q"].sum()
    welq = -cbc.get_data(text="WEL", kstpkper=last)[0]["q"].sum()
    idom = gwf.dis.idomain.array
    botm = gwf.dis.botm.array
    out = dict(gauge=float(-g["GAUGE"][-1] / 86.4), gauge_ss=float(-g["GAUGE"][0] / 86.4),
               gauge_inflow=float(g["GAUGE_IN"][-1] / 86.4), outlet=float(-g["OUTLET"][-1] / 86.4),
               dd=float(h0[hl, hr, hc] - h1[hl, hr, hc]), h0_hollins=float(h0[hl, hr, hc]),
               lake=float(lake1 / 86.4), lake_ss=float(lake0 / 86.4), wel_out=float(welq),
               min_sat_l1=float((h1[0] - botm[0])[idom[0] > 0].min()),
               min_h3_above_top=float((h1[2] - botm[1])[idom[2] > 0].min()),
               gauge_series=[float(-v / 86.4) for v in g["GAUGE"]])
    hds.close(); cbc.close()
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return out


def run_ensemble(q_new_ls: float = Q_PLAN_LS, **kw):
    return [simulate(p, q_new_ls, **kw) for p in read_sets()]


def statistics(res) -> dict:
    g = np.array([r["gauge"] for r in res]); dd = np.array([r["dd"] for r in res]); lk = np.array([r["lake"] for r in res])
    return {"gauge_mean_Ls": float(g.mean()), "gauge_p5_Ls": float(np.percentile(g, 5)),
            "prob_below_min": float((g < Q_MIN_LS).sum() / len(g)),
            "drawdown_hollins_p95_m": float(np.percentile(dd, 95)), "lake_outflow_mean_Ls": float(lk.mean())}


if __name__ == "__main__":
    t0 = time.time()
    res = run_ensemble(Q_PLAN_LS)
    ans = statistics(res)
    res0 = run_ensemble(0.0)          # most favourable end of the allowed range
    p0 = statistics(res0)["prob_below_min"]
    assert p0 > P_TARGET + 0.1, p0    # the reliability target is missed even without the wellfield
    ans["max_wellfield_rate_Ls"] = None
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    (HERE / "ensemble_results.json").write_text(json.dumps({
        "gauge_Ls_planned": [r["gauge"] for r in res], "gauge_Ls_no_wellfield": [r["gauge"] for r in res0],
        "drawdown_hollins_m": [r["dd"] for r in res], "lake_outflow_Ls": [r["lake"] for r in res],
        "prob_below_min_no_wellfield": p0, "min_sat_thickness_layer1_m": min(r["min_sat_l1"] for r in res),
        "min_head_above_top_layer3_m": min(r["min_h3_above_top"] for r in res)}, indent=1))
    print(json.dumps(ans, indent=1))
    print("gauge planned", np.round(np.sort([r["gauge"] for r in res]), 1))
    print("gauge no wellfield", np.round(np.sort([r["gauge"] for r in res0]), 1), "prob below min at 0 L/s:", p0)
    print("drawdown", np.round(np.sort([r["dd"] for r in res]), 2))
    print("lake", np.round(np.sort([r["lake"] for r in res]), 1), "steady gauge", np.round([r["gauge_ss"] for r in res][:5], 1))
    print("runtime_s", round(time.time() - t0, 1))
