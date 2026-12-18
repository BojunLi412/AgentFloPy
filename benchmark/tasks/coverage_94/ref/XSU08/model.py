"""XSU08 reference: Harbour Quarter ATES, heat recovered from the warm well and cooling delivered by the cold well
in the fourth operating year, over the 24 parameter sets.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
The delivered model (inputs/XSU08/model: regional + local GWF and GWE models with GWF-GWF and GWE-GWE exchanges)
is loaded with flopy, edited and run in a temporary folder. Units: metres, days, joules, degrees C.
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
INP = HERE.parents[1] / "inputs" / "XSU08"
NYEARS = 4
T_AMB, T_WARM, T_COLD = 11.0, 24.0, 6.0
RHO_CW = 1000.0 * 4180.0            # J/m3/K
STEPS = {"charge": 10, "discharge": 10}     # equal time steps in the 150-day phases; 2 in the rest phases
J_PER_MWH = 3.6e9
EFF_LIMIT = 0.40
AQ = (1, 2)                          # aquifer layers (0-based)


def read_inputs():
    with open(INP / "operation_schedule.csv") as f:
        sched = [(r["phase"], float(r["days"]), float(r["warm_well_m3_per_h"]), float(r["cold_well_m3_per_h"])) for r in csv.DictReader(f)]
    with open(INP / "parameter_sets.csv") as f:
        sets = [{k: float(v) for k, v in r.items() if k != "set"} for r in csv.DictReader(f)]
    assert len(sched) == 4 and sum(s[1] for s in sched) == 365.0
    return sched, sets


def simulate(p: dict, *, cold_inj_temp: bool = True, rest_rates: bool = True, both_models: bool = True, m3h: float = 24.0,
             w_to_jd: float = 86400.0, step_mult: int = 1, nyears: int = NYEARS, adv: str = "TVD",
             adv_exchange: str | None = None, keep: str | None = None) -> dict:
    sched, _ = read_inputs()
    ws = Path(keep) if keep else Path(tempfile.mkdtemp(prefix="xsu08_"))
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(str(ws))
    periods = []
    for _ in range(nyears):
        for (ph, days, qw, qc) in sched:
            periods.append((ph, days, qw, qc))
    sim.tdis.nper = len(periods)
    sim.tdis.perioddata = [(d, STEPS.get(ph, 2) * step_mult, 1.0) for ph, d, _, _ in periods]
    # --- parameters: the aquifer layers of BOTH the regional and the local model
    names = [("reg", "regt"), ("loc", "loct")] if both_models else [("loc", "loct")]
    for gname, ename in names:
        gwf, gwe = sim.get_model(gname), sim.get_model(ename)
        k = gwf.npf.k.array.copy()
        k[1], k[2] = p["k_upper_m_per_d"], p["k_lower_m_per_d"]
        gwf.npf.k = k
        k33 = gwf.npf.k33.array.copy()
        k33[1], k33[2] = p["k_upper_m_per_d"] / 10.0, p["k_lower_m_per_d"] / 10.0
        gwf.npf.k33 = k33
        kts = gwe.cnd.kts.array.copy()
        for l in AQ:
            kts[l] = p["kt_solid_W_per_m_K"] * w_to_jd
        gwe.cnd.kts = kts
        gwe.cnd.alh = p["alpha_L_m"]
        gwe.cnd.ath1 = p["alpha_L_m"] / 10.0
        por = gwe.est.porosity.array.copy()
        for l in AQ:
            por[l] = p["porosity"]
        gwe.est.porosity = por
    # --- advection scheme of both heat models and of the GWE-GWE exchange (the delivered model uses upstream weighting)
    if adv != "delivered":
        for ename in ("regt", "loct"):
            sim.get_model(ename).adv.scheme = adv
        exg = sim.get_package("regt_loct.gwegwe")
        exg.adv_scheme = adv_exchange or adv
    # --- regional gradient: fixed heads of the regional model (west edge stays at its head, east edge follows)
    reg = sim.get_model("reg")
    chd = reg.chd.stress_period_data.get_data(0)
    ncol = reg.dis.ncol.get_data()
    d = float(reg.dis.delr.array[0])
    hw = float(chd["head"][[c[2] == 0 for c in chd["cellid"]]][0])
    for i, c in enumerate(chd["cellid"]):
        if c[2] == ncol - 1:
            chd["head"][i] = hw - p["gradient"] * (ncol - 1) * d
    reg.chd.stress_period_data = {0: chd}
    # --- operation: MAW rates for every period (rest periods need RATE 0), MWE injection temperatures
    loc, loct = sim.get_model("loc"), sim.get_model("loct")
    maw = loc.get_package("WELLS")
    mwe = loct.get_package("WELLST")
    spd, tspd = {}, {}
    for iper, (ph, days, qw, qc) in enumerate(periods):
        if ph.startswith("rest") and not rest_rates:
            continue                      # trap: rest periods left out, the previous rates persist
        spd[iper] = [(0, "RATE", qw * m3h), (1, "RATE", qc * m3h)]
    maw.perioddata = spd
    tspd[0] = [(0, "RATE", T_WARM)] + ([(1, "RATE", T_COLD)] if cold_inj_temp else [])
    mwe.mweperioddata = tspd
    mwe.obs.initialize(filename="loct.mwe.obs", digits=12,
                       continuous={"wells.csv": [("t_warm", "temperature", (0,)), ("t_cold", "temperature", (1,)),
                                                 ("e_warm", "rate", (0,))]})
    maw.obs.initialize(filename="loc.maw.obs", digits=12,
                       continuous={"mawq.csv": [("q_warm", "rate", (0,)), ("q_cold", "rate", (1,))]})
    con = maw.connectiondata.get_data()
    warm_cells = [tuple(c["cellid"]) for c in con if c["ifno"] == 0]
    flopy.mf6.ModflowUtlobs(loct, digits=12, filename="loct.obs",
                            continuous={"cells.csv": [(f"tc{i}", "TEMPERATURE", c) for i, c in enumerate(warm_cells)]})
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, "\n".join(buf[-25:])
    w = np.genfromtxt(ws / "wells.csv", delimiter=",", names=True)
    q = np.genfromtxt(ws / "mawq.csv", delimiter=",", names=True)
    cc = np.genfromtxt(ws / "cells.csv", delimiter=",", names=True)
    t = w["time"]
    dt = np.diff(np.concatenate([[0.0], t]))
    # period index of every time step
    ends = np.cumsum([d for _, d, _, _ in periods])
    iper = np.searchsorted(ends + 1e-6, t)
    last = (nyears - 1) * 4
    ch, dis = iper == last, iper == last + 2
    qw, qc = q["Q_WARM"], q["Q_COLD"]
    assert np.allclose(qw[ch], 20.0 * m3h) and np.allclose(qw[dis], -20.0 * m3h)
    e_inj = float((qw[ch] * RHO_CW * (T_WARM - T_AMB) * dt[ch]).sum() / J_PER_MWH)
    e_rec = float((-qw[dis] * RHO_CW * (w["T_WARM"][dis] - T_AMB) * dt[dis]).sum() / J_PER_MWH)
    e_cold = float((-qc[ch] * RHO_CW * (T_AMB - w["T_COLD"][ch]) * dt[ch]).sum() / J_PER_MWH)
    # variants used by the trap runs
    e_rec_abs = float((-qw[dis] * RHO_CW * w["T_WARM"][dis] * dt[dis]).sum() / J_PER_MWH)           # relative to 0 C
    tcell = cc[cc.dtype.names[2]]                                                                    # lower aquifer cell
    e_rec_cell = float((-qw[dis] * RHO_CW * (tcell[dis] - T_AMB) * dt[dis]).sum() / J_PER_MWH)
    # the same recovered heat from the MWE energy rate of the well (relative to 0 C) minus the ambient share
    e_rec_budget = float(((-w["E_WARM"][dis] - (-qw[dis]) * RHO_CW * T_AMB) * dt[dis]).sum() / J_PER_MWH)
    out = dict(e_inj=e_inj, e_rec=e_rec, eff=e_rec / e_inj, e_cold=e_cold, e_rec_abs=e_rec_abs, e_rec_cell=e_rec_cell,
               e_rec_budget=e_rec_budget,
               t_warm_end=float(w["T_WARM"][dis][-1]), t_cold_end=float(w["T_COLD"][ch][-1]),
               q_rest=float(np.abs(qw[iper == last + 1]).max()))
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return out


def run_ensemble(**kw):
    _, sets = read_inputs()
    return [simulate(p, **kw) for p in sets]


def statistics(res, rec_key: str = "e_rec") -> dict:
    e = np.array([r[rec_key] for r in res]); eff = e / np.array([r["e_inj"] for r in res]); ec = np.array([r["e_cold"] for r in res])
    return {"heat_recovered_mean_MWh": float(e.mean()), "efficiency_p10": float(np.percentile(eff, 10)),
            "prob_efficiency_below_40pct": float((eff < EFF_LIMIT).sum() / len(eff)),
            "cooling_delivered_mean_MWh": float(ec.mean())}


if __name__ == "__main__":
    t0 = time.time()
    res = run_ensemble()
    ans = statistics(res)
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    (HERE / "ensemble_results.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(ans, indent=1))
    print("e_inj", res[0]["e_inj"], "eff", np.round(np.sort([r["eff"] for r in res]), 3))
    print("e_cold", np.round(np.sort([r["e_cold"] for r in res]), 1))
    print("e_rec", np.round(np.sort([r["e_rec"] for r in res]), 1), "cell-based", round(res[0]["e_rec_cell"], 1), "vs", round(res[0]["e_rec"], 1))
    print("runtime_s", round(time.time() - t0, 1))
