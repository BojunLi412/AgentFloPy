"""Checks of an iterative MF6 workflow (optimisation, calibration, sensitivity). Exit code 1 on any FAIL.

Usage:
  python check_iterate.py WS [--log iterate_log.json] [--gtol G] [--cond-max 1e3] [--s-max 2]
                             [--truth P1 [P2 ...]] [--analytical-rtol 0.02] [--min-change 100]
                             [--no-check-all]

WS holds the FINAL model (the run at the answer / estimate, mfsim.nam in WS) and iterate_log.json
written with tools_iterate.IterLog (as reference/iterate_template.py does): every run with its
params, normal termination, fresh outputs and outputs; the result; a "constraint" spec saying
how to recompute the constrained quantity from MF6 output with skills_v2/tools/mf6_read.py.

Checks (every kind):
  1. every logged run terminated normally AND rewrote its output files (P1: a failed run leaves the
     previous run's files in place; a convergence failure writes FRESH but unconverged heads)
  2. the final model in WS terminated normally and was run at the reported answer
  3. python skills_v2/tools/check_all.py WS passes (skipped with --no-check-all)
  4. the outputs change when the parameters change (P8: set_data without .write() reruns the old file)
Bisection (optimisation):
  5. no bracket error; the answer is feasible and the constraint is ACTIVE: |g(x) - limit| <= gtol
  6. one step beyond (x_beyond, |x_beyond - x| <= xtol) violates the constraint
  7. no evaluated run on the feasible side of x violates the constraint (FAIL), and the evaluated
     responses are monotone (WARN when not: the answer is the first crossing only; P4, e.g. C at a
     well vs Q). Runs with a tag (grid-check twins) are left out of this check.
  8. the constrained quantity recomputed from the FINAL model with mf6_read (drawdown_at the point,
     pumped_concentration, sfr_flow) equals the logged g(x) (P7: cell centre vs point, stale files)
  9. analytical inverse (if logged) within --analytical-rtol; grid check (if logged): WARN when the
     stated precision xtol is finer than the change of the answer between grids (P5)
Calibration:
 10. fit converged; standard error of the weighted regression s = sqrt(SSR/(n-k)) <= --s-max
     (s ~ 1 when the misfit matches the stated noise sigma)
 11. identifiable: condition number of the weighted log-parameter Jacobian <= --cond-max (P9) and
     finite confidence intervals; WARN if |correlation| > 0.95
 12. truth (logged, or --truth) inside every 95 % confidence interval (synthetic tests only)
 13. heads recomputed from the FINAL model at the observation points reproduce the logged residuals
Sensitivity / calibration finite differences:
 14. each FD step changes some output by >= --min-change x the solver closure outer_dvclose (P2)
 15. sensitivity: composite scaled sensitivities at two steps agree within 5 %
"""
from __future__ import annotations

import argparse
import json
import math
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parents[1] / "tools"
sys.dont_write_bytecode = True
sys.path.insert(0, str(TOOLS))

RES: list[tuple[str, str, str]] = []


def rep(status, name, info=""):
    RES.append((status, name, info))
    print(f"[{status}] {name}" + (f"  {info}" if info else ""))


def ok(cond, name, info=""):
    rep("PASS" if cond else "FAIL", name, info)
    return cond


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def feasible(v, limit, sense):
    return v <= limit if sense == "<=" else v >= limit


def dvclose(ws: Path) -> float:
    vals = []
    for ims in ws.glob("*.ims"):
        m = re.search(r"^\s*outer_dvclose\s+([-+0-9.eEdD]+)", ims.read_text(), re.M | re.I)
        if m:
            vals.append(float(m.group(1).replace("d", "e").replace("D", "e")))
    return max(vals) if vals else float("nan")


def recompute(ws: Path, con: dict, res: dict):
    import mf6_read as mr
    q = con.get("quantity")
    if q == "drawdown_at":
        return con["h0"] - float(mr.value_at(ws / con["file"], ws / con["grb"], con["x"], con["y"]))
    if q == "pumped_concentration":
        return float(mr.pumped_concentration(ws, con.get("package", "WEL-1")))
    if q == "sfr_flow":
        return float(mr.sfr_flow(ws, int(con["reach"])))
    if q == "value_at":
        return float(mr.value_at(ws / con["file"], ws / con["grb"], con["x"], con["y"], text=con.get("text", "HEAD")))
    return None


def run_check_all(ws: Path):
    cmd = [sys.executable, str(TOOLS / "check_all.py"), str(ws)]
    try:
        import importlib.util
        spec = importlib.util.spec_from_file_location("_ca", TOOLS / "check_all.py")
        m = importlib.util.module_from_spec(spec)
        sys.modules["_ca"] = m
        spec.loader.exec_module(m)
        if "iterate" in {c.key for c in m.REGISTRY}:
            cmd += ["--skip", "iterate"]                 # no recursion when registered
    except Exception:                                    # noqa: BLE001
        pass
    p = subprocess.run(cmd, capture_output=True, text=True)
    final = next((l for l in p.stdout.splitlines() if l.startswith("check_all: ")), "(no final line)")
    fails = [l for l in p.stdout.splitlines() if l.startswith("[FAIL]")]
    ok(p.returncode == 0, "final model passes check_all", final + ("; " + "; ".join(fails[:3]) if fails else ""))


def check_runs(log: dict, ws: Path):
    runs = log.get("runs", [])
    bad = [r for r in runs if not r.get("normal") or not r.get("fresh")]
    ok(runs and not bad, "every run terminated normally and rewrote its outputs",
       f"{len(runs)} runs" + (f"; {len(bad)} failed, e.g. run {bad[0]['i']} params={bad[0]['params']} "
                              f"normal={bad[0]['normal']} stale={bad[0].get('stale')}" if bad else ""))
    fin = log.get("final", {})
    lst = ws / "mfsim.lst"
    normal = lst.exists() and "Normal termination" in lst.read_text(errors="replace")[-4000:]
    ok(normal and fin.get("normal"), "final model in WS terminated normally", f"params={fin.get('params')}")
    # outputs change with parameters (only runs that completed)
    seen = {}
    for r in runs:
        if r.get("normal") and r.get("outputs") is not None:
            seen.setdefault(json.dumps(r["params"], sort_keys=True), json.dumps(r["outputs"], sort_keys=True))
    if len(seen) >= 2:
        ok(len(set(seen.values())) > 1, "outputs change when the parameters change",
           f"{len(seen)} distinct parameter sets -> {len(set(seen.values()))} distinct outputs")


def check_bisection(log, ws, a):
    r = log["result"]
    lim, sense, xtol = _f(r["limit"]), r.get("sense", "<="), _f(r.get("xtol"))
    gtol = a.gtol if a.gtol is not None else _f(r.get("gtol", 0.01 * abs(lim)))
    x, xb, gx, gb = _f(r["x"]), _f(r["x_beyond"]), _f(r["g_x"]), _f(r["g_beyond"])
    name = r.get("parameter", "x")
    if r.get("error"):
        ok(False, "bracket: one feasible and one infeasible end", r["error"])
    ok(feasible(gx, lim, sense) and abs(gx - lim) <= gtol, "constraint active at the answer",
       f"{name} = {x:.6g}: g = {gx:.6g} vs limit {lim:g} ({sense}), |diff| {abs(gx - lim):.3g} <= gtol {gtol:.3g}")
    ok(not feasible(gb, lim, sense) and abs(xb - x) <= xtol * (1 + 1e-9),
       "one step beyond the answer violates the constraint",
       f"{name} = {xb:.6g} (|step| {abs(xb - x):.3g} <= xtol {xtol:g}): g = {gb:.6g}")
    # all evaluated (x, g): from the runs of the constrained parameter + scan
    pts = []
    con = r.get("constraint", {})
    for run in log.get("runs", []):
        if run.get("normal") and run.get("outputs") and not run.get("tag"):
            pv = run["params"].get(name)
            gv = next(iter(run["outputs"].values()))
            if pv is not None:
                pts.append((_f(pv), _f(gv)))
    sc = r.get("scan") or {}
    pts += [(_f(px), _f(gv)) for px, gv in zip(sc.get("x", []), sc.get("g", []))]
    up = xb > x                                    # searching a maximum of the parameter
    side = [(px, gv) for px, gv in pts if (px < x if up else px > x)]
    viol = [(px, gv) for px, gv in side if not feasible(gv, lim, sense)]
    ok(not viol, "no evaluated run on the feasible side of the answer violates the constraint",
       f"{len(side)} runs" + (f"; e.g. {name} = {viol[0][0]:.6g} gives g = {viol[0][1]:.6g}" if viol else ""))
    if len(pts) >= 3:
        o = np.argsort([p[0] for p in pts])
        g = np.array([pts[i][1] for i in o])
        d = np.diff(g)
        tol = 1e-9 * max(1.0, np.abs(g).max())
        mono = np.all(d >= -tol) or np.all(d <= tol)
        # not monotone: only a WARN if the answer is still the first crossing (the check above)
        rep("PASS" if mono else ("WARN" if not viol else "FAIL"), "response monotone over every evaluated value",
            f"{len(pts)} values" + ("" if mono else f"; not monotone (g from {g.min():.4g} to {g.max():.4g}): "
                                    "the answer is valid only as the FIRST crossing; say so (P4)"))
    v = recompute(ws, con, r)
    if v is not None:
        ok(abs(v - gx) <= 1e-6 * max(1.0, abs(gx)), f"{con['quantity']} recomputed from the final model = logged g(x)",
           f"{v:.6g} vs logged {gx:.6g}" + ("" if abs(v - gx) <= 1e-6 * max(1.0, abs(gx))
                                            else " (logged value read elsewhere: cell centre? stale file?)"))
    an = r.get("analytical")
    if an:
        rel = abs(x - _f(an["x"])) / abs(_f(an["x"]))
        ok(rel <= a.analytical_rtol, f"answer vs analytical {an['name']}",
           f"{x:.6g} vs {_f(an['x']):.6g} ({100 * rel:.2f} % <= {100 * a.analytical_rtol:g} %)")
    gc = r.get("grid_check")
    if gc:
        dxs, xs = gc["dx"], [_f(v) for v in gc["x"]]
        d = abs(xs[0] - xs[1])
        rep("PASS" if xtol >= d else "WARN", "stated precision vs grid change of the answer",
            f"xtol {xtol:g} vs |{xs[0]:.6g} - {xs[1]:.6g}| = {d:.3g} (dx {dxs[0]:g} -> {dxs[1]:g})"
            + ("" if xtol >= d else f": report +-{d:.2g}, not +-{xtol:g} (P5)"))
    if "superposition_x" in r:
        sx = _f(r["superposition_x"])
        ok(abs(sx - x) <= xtol, "linear model: superposition answer = bisection answer", f"{sx:.6g} vs {x:.6g}")


def fd_change(log, ws, a, J, p, steps, sigma, logp=False):
    dv = dvclose(ws)
    if not math.isfinite(dv):
        return
    J = np.asarray(J, float)
    worst = []
    for st in steps:
        for j in range(J.shape[1]):
            h = st * (1.0 if logp else abs(p[j]))
            dh = np.max(np.abs(J[:, j])) * h * (sigma if sigma else 1.0)
            worst.append((dh, st, j))
    dh, st, j = min(worst)
    ok(dh >= a.min_change * dv, f"FD steps change outputs by >= {a.min_change:g} x outer_dvclose",
       f"smallest max|dy| {dh:.3g} (parameter {j + 1}, rel step {st:g}) vs dvclose {dv:g}")


def check_calibration(log, ws, a):
    r = log["result"]
    names = r["names"]
    p = [_f(v) for v in r["p"]]
    ok(bool(r.get("success")), "least squares converged", f"nfev={r.get('nfev')}, {len(log.get('runs', []))} runs")
    s = _f(r["s"])
    ok(s <= a.s_max, "residuals match the noise: s = sqrt(SSR/(n-k)) <= s_max",
       f"s = {s:.3f} (n={r['n']}, k={r['k']}, sigma={r.get('sigma')}; RMS "
       f"{math.sqrt(np.mean(np.square([_f(v) for v in r['residuals']]))):.4g})")
    ci = [(_f(lo), _f(hi)) for lo, hi in r["ci95"]]
    finite = all(math.isfinite(lo) and math.isfinite(hi) and lo > 0 for lo, hi in ci)
    cond = _f(r["cond"])
    cmax = a.cond_max if a.cond_max is not None else _f(r.get("cond_max", 1e3))
    ok(cond <= cmax and finite, "parameters identifiable (condition number, finite CI)",
       f"cond = {cond:.4g} <= {cmax:g}; " + ", ".join(f"{n} = {v:.4g} [{lo:.4g}, {hi:.4g}]"
                                                       for n, v, (lo, hi) in zip(names, p, ci)))
    corr = np.array([[_f(v) for v in row] for row in r.get("corr", [])]) if r.get("corr") else None
    if corr is not None and corr.size > 1:
        off = np.abs(corr - np.diag(np.diag(corr)))
        mc = float(np.nanmax(off)) if np.isfinite(off).any() else float("nan")
        rep("PASS" if mc <= 0.95 else "WARN", "parameter correlation |r| <= 0.95", f"max |r| = {mc:.3f}")
    truth = a.truth or r.get("truth")
    if truth:
        inside = [lo <= t <= hi for t, (lo, hi) in zip(truth, ci)]
        ok(all(inside), "truth inside the 95 % confidence intervals",
           ", ".join(f"{n}: {t:g} in [{lo:.4g}, {hi:.4g}]" for n, t, (lo, hi) in zip(names, truth, ci)))
    obs = r.get("obs")
    con = r.get("constraint", {})
    if obs and con.get("file"):
        import mf6_read as mr
        hs = np.array([mr.value_at(ws / con["file"], ws / con["grb"], o["x"], o["y"]) for o in obs])
        res = hs - np.array([_f(o["h_obs"]) for o in obs])
        d = float(np.max(np.abs(res - np.array([_f(v) for v in r["residuals"]]))))
        ok(d <= 1e-5, "final model reproduces the logged residuals", f"max diff {d:.2g} m")


def check_sensitivity(log, ws, a):
    r = log["result"]
    c1, c2 = np.array([_f(v) for v in r["css"]]), np.array([_f(v) for v in r["css_2"]])
    rel = np.abs(c1 - c2) / np.maximum(np.abs(c1), 1e-30)
    ok(np.all(rel <= 0.05), "composite scaled sensitivities agree at two FD steps",
       f"steps {r['rel_step']}: " + ", ".join(f"{n} {x:.4g}/{y:.4g}" for n, x, y in zip(r["names"], c1, c2)))
    p = [_f(v) for v in r["p"]]
    sig = _f(r.get("sigma", 1.0))
    dss = np.array([[_f(v) for v in row] for row in r["dss"]])
    J = dss * sig / np.array(p)[None, :]                       # dy/dp
    fd_change(log, ws, a, J, p, r["rel_step"], None)
    rep("PASS", "ranking by composite scaled sensitivity", " > ".join(r.get("rank", [])))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--log", default="iterate_log.json")
    ap.add_argument("--gtol", type=float, default=None, help="constraint tolerance (default: logged gtol)")
    ap.add_argument("--cond-max", type=float, default=None)
    ap.add_argument("--s-max", type=float, default=2.0)
    ap.add_argument("--truth", type=float, nargs="+", default=None)
    ap.add_argument("--analytical-rtol", type=float, default=0.02)
    ap.add_argument("--min-change", type=float, default=100.0)
    ap.add_argument("--no-check-all", action="store_true")
    a = ap.parse_args()
    ws = a.ws.resolve()
    lp = ws / a.log
    if not lp.exists():
        print(f"[FAIL] {lp} not found: write it with tools_iterate.IterLog")
        return 1
    log = json.loads(lp.read_text())
    print(f"check_iterate: {ws}  kind={log.get('kind')} mode={log.get('meta', {}).get('mode')}")
    check_runs(log, ws)
    if not a.no_check_all:
        run_check_all(ws)
    kind = log.get("kind")
    if kind == "bisection":
        check_bisection(log, ws, a)
    elif kind == "calibration":
        check_calibration(log, ws, a)
        r = log["result"]
        if r.get("J") is not None and r.get("rel_step"):
            lp_ = bool(r.get("log_params", True))
            fd_change(log, ws, a, r["J"], [_f(v) for v in r["p"]],
                      [r["rel_step"] / math.log(10) if lp_ else r["rel_step"]], _f(r.get("sigma")), logp=lp_)
    elif kind == "sensitivity":
        check_sensitivity(log, ws, a)
    else:
        rep("FAIL", "known log kind", f"kind={kind!r}")
    nf = sum(s == "FAIL" for s, _, _ in RES)
    nw = sum(s == "WARN" for s, _, _ in RES)
    print(f"SUMMARY check_iterate: {len(RES)} checks, {nf} FAIL, {nw} WARN -> {'FAIL' if nf else 'PASS'}")
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main())
