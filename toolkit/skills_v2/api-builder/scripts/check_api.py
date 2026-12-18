"""Checks of a MODFLOW 6 run driven through the API (libmf6 / modflowapi). Exit code 1 on any FAIL.

Usage:
  python check_api.py WS [--log api_log.json] [--exe MF6] [--no-replay] [--replay-tol 1e-6]
                         [--max-disc 0.01] [--rtol 1e-9] [--htol H]

WS holds the simulation run through the API and WS/api_log.json written with tools_api.ApiLog (as
reference/api_template.py does): every time step (period, step, times, convergence, the API-set values and
the budget rates they must produce), the declared API-set stresses ("series"), a rule or bucket spec, and
WS/api_final_x.npy (MODEL/X in memory at the end of the run). The input files cannot show what the API
changed (details.md P5), so this log is how check_all finds and checks an API run.

Checks (every API run):
  1. finalize called: log finalized = true AND mfsim.lst ends with Normal termination (P6)
  2. every time step converged: log converged flags AND no "FAILED TO MEET SOLVER CONVERGENCE CRITERIA"
     in the model .lst (the API run still ends with Normal termination: P8)
  3. final X in memory = the last head record of the head file (in-memory reads = file reads)
  4. API-set stresses reach the budget: for every declared package, the budget-file rate of every step
     (mf6_read.budget_term) = the rate the log says the step must have (|d| <= rtol x scale)
     (P3: set before prepare_time_step a period's input overwrites it; P11: units)
  5. budget: |IN - OUT| of every step <= --max-disc % of the run's largest TOTAL IN (P9: a stress changed
     after convergence enters the budget, not the heads: 115.79 %). Not the printed PERCENT DISCREPANCY:
     with the well off near steady state it reaches 25 % from IN - OUT = -6e-8 m3/d (details.md P9)
  6. input files reproduce the API run: the plain mf6 (--exe, default <repo>/.bin/mf6) on a copy of the
     input files gives the same heads within --replay-tol m (P5: write the API-set values back)
Rule runs (log "rule"):
  7. control head >= limit - htol in every step in which the well pumps (P3 lag, decision from the
     previous step)
  8. control head in the log = the head file at the control point (mf6_read.series_at)
  9. the rate is reduced only when the limit binds: throttle |h - limit| <= htol (or off with h < limit);
     cutoff: the trial head with the full demand was below the limit
 10. the manual stress-period equivalent (one period per step, logged rates) = the API run (log compare)
Coupled bucket runs (log "bucket"):
 11. bucket water balance closes every step: S1 - S0 = (P + I - ET - R) dt
 12. bucket + aquifer water balance closes over the run: dS_bucket = (P - ET) A dt + (CHD + STO) dt
High-level runs (log compare lowlevel_*):
 13. modflowapi callbacks = the low-level loop: max |dh| and max |dq| <= 1e-6
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent))                       # tools_api.py
sys.path.insert(0, str(HERE.parents[1] / "tools"))         # mf6_read.py
import tools_api as ta  # noqa: E402
from mf6_read import budget_term, series_at  # noqa: E402

RES = []


def rep(status, name, info=""):
    RES.append(status)
    print(f"[{status}] {name}" + (f"  {info}" if info else ""))


def ok(cond, name, info=""):
    rep("PASS" if cond else "FAIL", name, info)
    return cond


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws")
    ap.add_argument("--log", default=ta.LOG)
    ap.add_argument("--exe", default=str(ta.REPO / ".bin" / "mf6"))
    ap.add_argument("--no-replay", action="store_true")
    ap.add_argument("--replay-tol", type=float, default=1e-6, help="m (default 1e-6 = 100 x IMS dvclose 1e-8)")
    ap.add_argument("--max-disc", type=float, default=0.01, help="percent")
    ap.add_argument("--rtol", type=float, default=1e-9)
    ap.add_argument("--htol", type=float, default=None, help="rule tolerance (default: from the log)")
    a = ap.parse_args()
    ws = Path(a.ws)
    p = ws / a.log
    try:
        log = json.loads(p.read_text())
    except (OSError, ValueError) as e:
        ok(False, "api_log.json present and readable", str(e))
        return 1
    steps = log.get("steps", [])
    model = log.get("meta", {}).get("model", log.get("model", "gwf")).lower()
    lst, hds, cbc, grb = (ws / f"{model}.{s}" for s in ("lst", "hds", "cbc", "dis.grb"))
    print(f"API run: mode {log.get('mode')}, {len(steps)} steps, MF6 {log.get('mf6_version', '?')}, model {model}")

    # 1. finalize
    sim_lst = (ws / "mfsim.lst").read_text(errors="replace") if (ws / "mfsim.lst").exists() else ""
    ok(bool(log.get("finalized")) and ta.NORMAL in sim_lst[-3000:], "finalize called (log) and mfsim.lst Normal termination",
       f"log finalized={log.get('finalized')}, Normal termination={'yes' if ta.NORMAL in sim_lst else 'NO'}")
    # 2. convergence
    nbad_log = sum(not s.get("converged", False) for s in steps)
    nbad_lst = ta.unconverged(lst)
    ok(len(steps) > 0 and nbad_log == 0 and nbad_lst == 0, "every time step converged",
       f"{nbad_log} unconverged in the log, {nbad_lst} 'FAILED TO MEET' in {lst.name}")
    # 3. final X = last head record
    import flopy
    hf = flopy.utils.HeadFile(str(hds)) if hds.exists() else None
    xf = ws / (log.get("final_x") or ta.XFILE)
    if hf is None or not xf.exists():
        ok(False, "final X in memory = last head record", f"missing {hds.name if hf is None else xf.name}")
    else:
        h = np.asarray(hf.get_data(totim=hf.get_times()[-1])).ravel()
        x = np.load(xf).ravel()
        if x.size != h.size and grb.exists():
            idm = flopy.mf6.utils.MfGrdFile(str(grb)).idomain.ravel()
            h = h[idm > 0]
        d = float(np.abs(x - h).max()) if x.size == h.size else float("inf")
        ok(d <= 1e-10, "final X in memory = last head record", f"max |dh| {d:.2e} m ({x.size} values, "
           f"{len(hf.get_times())} records for {len(steps)} steps)")
    # 4. API-set stresses reach the budget
    worst, where = 0.0, ""
    for pkg, spec in log.get("series", {}).items():
        term = spec.get("term", pkg.split("-")[0])
        for s in steps:
            want = s.get("budget", {}).get(pkg)
            if want is None:
                continue
            try:
                got = float(budget_term(str(cbc), term, s["t1"], package=pkg))
            except (KeyError, ValueError) as e:
                got = float("nan")
                where = f"{pkg}: {e}"
            scale = max(abs(want), 1.0)
            err = abs(got - want) / scale if np.isfinite(got) else float("inf")
            if err > worst:
                worst, where = err, f"{pkg} t={s['t1']:g}: budget {got:.6g} vs API {want:.6g} m3/d"
    if log.get("series"):
        ok(worst <= a.rtol, "API-set stresses reach the budget (every step)",
           f"worst relative difference {worst:.2e}" + (f" at {where}" if where else ""))
    # 5. budget discrepancy, relative to the run's largest flow (a step with almost no flow has a meaningless %)
    bal = ta.lst_rate_balance(lst)
    disc = ta.lst_discrepancy(lst)
    if bal:
        scale = max(t for t, _ in bal)
        worst = max(abs(d) for _, d in bal)
        ok(worst <= a.max_disc / 100.0 * scale, f"budget IN - OUT <= {a.max_disc} % of the largest TOTAL IN",
           f"max |IN - OUT| {worst:.3g} vs largest TOTAL IN {scale:.6g} m3/d ({100 * worst / scale:.2e} %); "
           f"max printed PERCENT DISCREPANCY {max(abs(v) for v in disc):.2f} %")
    else:
        rep("SKIP", "budget IN - OUT", f"no budget table in {lst.name}: not checked (add printrecord BUDGET ALL to OC)")
    # 6. replay
    if a.no_replay:
        rep("SKIP", "input files reproduce the API run", "not replayed (--no-replay)")
    elif not Path(a.exe).exists():
        rep("SKIP", "input files reproduce the API run", f"not replayed: no mf6 executable at {a.exe} (pass --exe)")
    else:
        r = ta.replay(ws, a.exe)
        ok(r["normal"] and r["max_dh"] <= a.replay_tol, "input files reproduce the API run (plain mf6 replay)",
           f"max |dh| {r['max_dh']:.2e} m over {r['nrec']} records (tol {a.replay_tol:g}); "
           f"write-back: {', '.join(log.get('writeback', {})) or 'none'}")
    comp = log.get("compare", {})
    # 7-10 rule
    rule = log.get("rule")
    if rule:
        lim = float(rule["limit"])
        htol = a.htol if a.htol is not None else float(rule.get("htol", 1e-5))
        on = [s for s in steps if s["q"] < 0.0]
        low = [s for s in on if s["h_ctrl"] < lim - htol]
        w = min(on, key=lambda s: s["h_ctrl"]) if on else None
        ok(not low, "control head >= limit - htol whenever the well pumps",
           f"{len(low)} of {len(on)} pumping steps below {lim} - {htol:g}" +
           (f"; lowest {w['h_ctrl']:.5f} m at t={w['t1']:g} (q {w['q']:.1f})" if w else ""))
        c = log.get("ctrl", {})
        if hf is not None and grb.exists() and "x" in c:
            t, v = series_at(str(hds), str(grb), c["x"], c["y"])
            lg = np.array([s["h_ctrl"] for s in steps])
            d = float(np.abs(v - lg).max()) if len(v) == len(lg) else float("inf")
            ok(d <= 1e-8, "control head in the log = head file at the control point", f"max |d| {d:.2e} m")
        bad = []
        for s in steps:
            if s["q"] == s["demand"]:
                continue
            if rule["kind"] == "throttle":
                good = abs(s["h_ctrl"] - lim) <= htol or (s["q"] == 0.0 and s["h_ctrl"] < lim)
            else:
                good = s["q"] == 0.0 and s.get("h_trial", lim) < lim
            if not good:
                bad.append(s["t1"])
        nred = sum(s["q"] != s["demand"] for s in steps)
        ok(not bad, "rate reduced only when the limit binds", f"{nred} reduced steps; not justified at t = {bad[:5]}")
        if "manual_sp_max_dh" in comp:
            ok(comp["manual_sp_max_dh"] <= a.replay_tol, "manual stress-period equivalent = API run",
               f"max |dh| {comp['manual_sp_max_dh']:.2e} m (tol {a.replay_tol:g})")
    # 11-12 bucket
    b = log.get("bucket")
    if b:
        mm = float(b.get("mm_to_m", 1e-3))
        area = float(b["area"])
        e1 = max(abs(s["S1"] - s["S0"] - (s["P"] + s["I"] - s["ET"] - s["R"]) * s["dt"]) for s in steps)
        ok(e1 <= 1e-9, "bucket water balance closes every step", f"max |S1 - S0 - (P + I - ET - R) dt| {e1:.2e} mm")
        dsb = (steps[-1]["S1"] - steps[0]["S0"]) * mm * area
        pet = sum((s["P"] - s["ET"]) * s["dt"] for s in steps) * mm * area
        aq = 0.0
        gross = abs(pet) + abs(dsb)
        for term in ("CHD", "STO-SS"):
            for s in steps:
                v = float(budget_term(str(cbc), term, s["t1"])) * s["dt"]
                aq += v
                gross += abs(v)
        res = dsb - pet - aq
        ok(abs(res) <= 1e-6 * gross, "bucket + aquifer water balance closes",
           f"dS_bucket {dsb:.3f} = (P - ET) A {pet:.3f} + (CHD + STO) {aq:.3f} m3; residual {res:.3e} m3 "
           f"({abs(res) / gross:.1e} of the gross)")
    # 13 high level
    if "lowlevel_max_dh" in comp:
        qs = max((abs(s["q"]) for s in steps), default=1.0)
        ok(comp["lowlevel_max_dh"] <= 1e-6 and comp["lowlevel_max_dq"] <= 1e-6 * max(qs, 1.0),
           "modflowapi callbacks = low-level loop", f"max |dh| {comp['lowlevel_max_dh']:.2e} m, max |dq| "
           f"{comp['lowlevel_max_dq']:.2e} m3/d")
    nf = RES.count("FAIL")
    print(f"check_api: {len(RES)} checks, {nf} FAIL, {RES.count('WARN')} WARN, {RES.count('SKIP')} SKIP "
          f"-> {'FAIL' if nf else 'PASS'}")
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main())
