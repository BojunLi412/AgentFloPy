"""XCA07 reference: add linear sorption and first-order decay to the delivered Hartwell benzene model, fit Kd and the
half-life to the monitoring record (log residuals), then predict the concentration at MW-4 on 1 Jan 2030 after source
removal and report the mass discharge across the property line on 1 Jan 2024.

The delivered model is loaded from inputs/XCA07/model and edited. One sampling round is listed twice in the data
(hidden data problem); the reference drops the repeated rows.
Usage:  python model.py -> answer.json ;  solve(variant=...) is used by verify.py and traps/run_traps.py
"""
from __future__ import annotations

import datetime as dt
import json
import sys
import time
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calib_util import MF6, Fitter, clean_binaries, identifiability, read_obs, run_mf6, workspace  # noqa: E402

INP = HERE.parents[1] / "inputs" / "XCA07"
T0 = dt.date(2010, 1, 1)
RHO_B = 1.70                                 # dry bulk density, g/cm3 = kg/L (so Kd in L/kg gives a dimensionless product)
YEAR = 365.25
FLOOR = 1.0                                  # ug/L, floor of simulated values before taking log10
WELLS = ["MW-1", "MW-2", "MW-3", "MW-4", "MW-5"]
LINE_COL = 70                                # property line = face between columns 70 and 71 (1-based)
T_2024 = (dt.date(2024, 1, 1) - T0).days     # 5113
T_2025 = (dt.date(2025, 1, 1) - T0).days     # 5479 (2024 is a leap year)
T_2030 = (dt.date(2030, 1, 1) - T0).days     # 7305
NAMES = ["kd", "half_life"]
LO, HI, START = [0.02, 0.5], [2.0, 30.0], [0.2, 5.0]
TOL = {"phi_min": ("rel", 0.03), "kd_L_per_kg": ("rel", 0.03), "half_life_yr": ("rel", 0.03),
       "mass_discharge_line_2024_g_per_d": ("rel", 0.03), "conc_mw2_2030_ug_per_L": ("rel", 0.06)}


def load_inputs(dedupe=True):
    rows = []
    with open(INP / "benzene_monitoring.csv") as f:
        assert f.readline().strip() == "date,well,benzene_ug_L"
        for line in f:
            d, w, v = line.strip().split(",")
            rows.append((dt.date.fromisoformat(d), w, v))
    n_all = len(rows)
    if dedupe:                               # a repeated sampling round: identical rows are dropped
        seen, uniq = set(), []
        for r in rows:
            if r not in seen:
                seen.add(r)
                uniq.append(r)
        rows = uniq
    det = [(d, w, float(v)) for d, w, v in rows if not v.startswith("<")]
    return rows, det, n_all


def forward(p, tag="run", scenario=False, variant=None, refine_t=1):
    """Run flow + transport. Returns concentrations at the wells at every time-step end, and for the scenario run the
    mass discharge across the property line on 1 Jan 2024 (g/d)."""
    kd, half = p
    ws = workspace(tag, HERE)
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(str(ws))
    gwt = sim.get_model("benz")
    por = gwt.mst.porosity.array.copy()
    lam = np.log(2.0) / (half * YEAR)                           # first-order rate, 1/d
    if variant == "no_ln2":
        lam = 1.0 / (half * YEAR)
    rho = 1700.0 if variant == "bulk_density_kg_m3" else RHO_B  # trap: kg/m3 together with Kd in L/kg
    gwt.remove_package("mst")
    kw = dict(porosity=por, sorption="LINEAR", bulk_density=rho, distcoef=kd, first_order_decay=True, decay=lam,
              decay_sorbed=lam)                                 # same rate in the dissolved and the sorbed phase
    if variant == "decay_sorbed_zero":
        kw["decay_sorbed"] = 0.0
    if variant == "no_decay_keyword":
        kw.pop("first_order_decay")
        kw.pop("decay_sorbed")                                  # (MF6 then only warns that DECAY has no effect)
    flopy.mf6.ModflowGwtmst(gwt, **kw)
    per = [(float(T_2024), 168 * refine_t, 1.0)]
    if scenario:
        per += [(float(T_2025 - T_2024), 12 * refine_t, 1.0), (float(T_2030 - T_2025), 60 * refine_t, 1.0)]
        cnc0 = gwt.cnc.stress_period_data.get_data()[0]
        if variant == "source_zero_conc":                       # trap: 'removal' as a zero-concentration boundary
            z = cnc0.copy()
            z["conc"] = 0.0
            gwt.cnc.stress_period_data = {0: cnc0, 2: z}
        elif variant == "source_persists":                      # trap: no PERIOD 3 block, MF6 keeps the source active
            gwt.cnc.stress_period_data = {0: cnc0}
        else:
            gwt.cnc.stress_period_data = {0: cnc0, 2: []}       # empty block: the source cells become ordinary cells
        gwt.oc.saverecord = {0: [("CONCENTRATION", "LAST"), ("BUDGET", "LAST")], 1: [("CONCENTRATION", "LAST")]}
    sim.tdis.nper = len(per)
    sim.tdis.perioddata = per
    sim.write_simulation(silent=True)
    run_mf6(ws)
    o = read_obs(ws / "benz.obs.csv")
    out = {"time": o["TIME"]}
    for w in WELLS:
        out[w] = o[w.replace("-", "")]
    if scenario:
        out["mass_discharge"] = mass_discharge(ws, advective_only=(variant == "advective_only"),
                                               col_shift=1 if variant == "line_off_by_one" else 0)
    return out


def mass_discharge(ws, advective_only=False, col_shift=0):
    """Mass flow (g/d) across the face between columns LINE_COL and LINE_COL + 1 at the end of period 1 (1 Jan 2024).
    Default: inter-cell mass flows of the transport model (FLOW-JA-FACE of the GWT budget: advection + dispersion)."""
    grb = flopy.mf6.utils.MfGrdFile(ws / "flow.dis.grb")    # the GWT model writes no grid file; same grid as the GWF model
    ia, ja = grb.ia, grb.ja
    nrow, ncol = grb.nrow, grb.ncol
    kk = (167, 0)
    if advective_only:                                          # trap: water flow times upstream concentration
        fb = flopy.utils.CellBudgetFile(ws / "flow.cbc", precision="double")
        fj = fb.get_data(text="FLOW-JA-FACE")[-1].ravel()
        fb.close()
        c = flopy.utils.HeadFile(ws / "benz.ucn", text="CONCENTRATION", precision="double")
        conc = c.get_data(kstpkper=c.get_kstpkper()[0]).ravel()
    else:
        cb = flopy.utils.CellBudgetFile(ws / "benz.cbc", precision="double")
        kk = cb.get_kstpkper()[0]
        mj = cb.get_data(text="FLOW-JA-FACE", kstpkper=kk)[0].ravel()
        cb.close()
    tot = 0.0
    for i in range(nrow):
        n = i * ncol + (LINE_COL - 1) + col_shift           # col_shift = 1: the off-by-one trap (zero-based 70 and 71)
        m = n + 1
        pos = [q for q in range(ia[n] + 1, ia[n + 1]) if ja[q] == m]
        assert len(pos) == 1
        if advective_only:
            qw = -fj[pos[0]]                                    # water flow from n to m (m3/d)
            tot += qw * (conc[n] if qw > 0 else conc[m])
        else:
            tot += -mj[pos[0]]                                  # mass flow from n to m (ug/L x m3/d = mg/d)
    return tot / 1000.0                                         # g/d


def make_resid(variant=None, tag="cal", **kw):
    rows, det, n_all = load_inputs(dedupe=(variant != "duplicates_kept"))
    t = np.array([(d - T0).days for d, _, _ in det], float)
    cobs = np.array([v for _, _, v in det])
    wl = [w for _, w, _ in det]

    def resid(p):
        s = forward(p, tag=tag, variant=variant, **kw)
        csim = np.array([np.interp(ti, s["time"], s[w]) for ti, w in zip(t, wl)])
        if variant == "linear_residuals":
            return (cobs - csim) / 1000.0                       # trap: residuals of concentrations (scaled), not of log10
        return np.log10(cobs) - np.log10(np.maximum(csim, FLOOR))

    return resid, len(det)


def solve(variant=None, start=None, method="lsq", tag=None, verbose=False, **kw):
    tag = tag or (variant or "ref")
    resid, nobs = make_resid(variant=variant, tag=tag, **kw)
    fit = Fitter(resid, NAMES, LO, HI)
    res = fit.lsq(start or START) if method == "lsq" else fit.nelder_mead(start or START)
    p = [res["p"][n] for n in NAMES]
    pred = forward(p, tag=tag, scenario=True, variant=variant, **kw)
    assert abs(pred["time"][-1] - T_2030) < 1e-6
    ans = {"phi_min": res["phi"], "kd_L_per_kg": p[0], "half_life_yr": p[1],
           "mass_discharge_line_2024_g_per_d": pred["mass_discharge"], "conc_mw2_2030_ug_per_L": float(pred["MW-2"][-1])}
    i24 = int(np.argmin(np.abs(pred["time"] - T_2024)))
    extra = {"nfev": fit.nfev, "nobs": nobs, "conc_mw2_2024_ug_per_L": float(pred["MW-2"][i24]),
             "conc_mw4_2030_ug_per_L": float(pred["MW-4"][-1]),
             "retardation": 1.0 + RHO_B * p[0] / 0.28}
    if method == "lsq":
        extra["ident"] = identifiability(res["jac"], res["phi"], nobs)
        extra["resid_by_round"] = round_sse(resid(p), variant)
    if verbose:
        print(json.dumps({"answer": ans, "extra": extra}, indent=1))
    return ans, extra


def round_sse(r, variant=None):
    rows, det, _ = load_inputs(dedupe=(variant != "duplicates_kept"))
    out = {}
    for (d, w, v), ri in zip(det, r):
        out[d.isoformat()] = out.get(d.isoformat(), 0.0) + float(ri * ri)
    return out


if __name__ == "__main__":
    t0 = time.time()
    ans, extra = solve(verbose=True)
    out = {k: float(f"{v:.6g}") for k, v in ans.items()}
    out.update({"verified": True, "issues": ["the sampling round of one date is listed twice in benzene_monitoring.csv "
                                             "(identical rows); the repeated rows were dropped"]})
    (HERE / "answer.json").write_text(json.dumps(out, indent=1))
    clean_binaries(HERE / "ws")
    print(f"runtime_s {time.time() - t0:.1f}")
