"""Helpers for iterative MODFLOW 6 workflows: repeated runs, bisection, least squares, sensitivities.
Tested on MF6 6.8.1 / flopy 3.11.0 / scipy 1.18 by `python tools_iterate.py --test [--exe MF6]`
and by scripts/selftest.py.

  run_mf6(ws, exe, outputs=(), timeout=None) -> RunResult(ok, normal, seconds, t_start, fresh, tail)
      one MF6 run in ws (subprocess); ok = "Normal termination" in a mfsim.lst written by THIS run
      and every file in `outputs` rewritten by this run (mtime >= start). Never read outputs if not ok
      (a convergence failure writes FRESH unconverged heads; an input error leaves the previous
      run's files in place: details.md P1).
  Runner(sim, apply, read, exe, outputs, ws=None, log=None, tag=None)
      .run(params) -> dict of outputs. apply(sim, params) changes flopy data and returns the
      packages it changed; only those are rewritten (details.md P8). read(ws) -> dict.
      Raises RunFailed (never returns stale numbers). Each run is appended to log (IterLog), with
      `tag` (e.g. "dx20" for a grid-check twin: check_iterate keeps tagged runs out of the
      monotonicity checks of the main search).
      .clone(ws) -> a Runner on a COPY of the workspace (parallel runs: details.md P6).
  bisect_limit(g, x_ok, x_bad, limit, xtol, sense="<=", log=None) -> dict
      x_ok satisfies g(x) <= limit (sense "<=") or >= limit (sense ">="), x_bad violates it; halves
      [x_ok, x_bad] until |x_bad - x_ok| <= xtol. Returns x (the last feasible x: the answer, never
      the midpoint), x_beyond (the infeasible end, xtol away), g_x, g_beyond, n_runs, history, monotone.
      Works for a minimum (x_bad < x_ok) and a maximum (x_bad > x_ok). Raises BracketError if the
      ends are not one feasible and one infeasible (details.md P4); raise_on_bracket=False returns
      the dict with "error" instead (log it, report it).
  scan(g, xs) -> (xs, ys); is_monotone(xs, ys, tol=0) -> +1 / -1 / 0 (0 = not monotone)
  check_active(g_x, g_beyond, limit, gtol, sense="<=") -> (ok, text): constraint active at the answer
      (|g_x - limit| <= gtol) and violated one step beyond.
  fit(resid, p0, names, log_params=True, sigma=None, rel_step=0.01, **kw) -> dict
      scipy.optimize.least_squares on log10 parameters (details.md P12); then a CENTRAL-difference
      Jacobian at the optimum (rel_step, details.md P2) -> standard errors, 95 % confidence intervals
      (Student t, n - p dof), correlation, cond (condition number of the weighted, log-scaled
      Jacobian), identifiable (cond <= 1e3 and no zero column).
  multistart(resid, starts, names, **fit_kw) -> list of fit dicts, best first (details.md P3)
  jacobian(f, p, rel_step=0.01, central=True, log_params=False) -> J (n_obs x n_par)
  sensitivities(f, p, names, sigma=1.0, rel_step=0.01) -> dict: J, dss (dy/dp * p / sigma),
      css (composite scaled sensitivity), rank by css
  step_scan(f, p, j, steps) -> [(step, derivative)] (central) to pick a step (details.md P2)
  thiem_qmax(T, R, r, s_lim); dupuit_qmax(K, h0, R, r, s_lim); theis_qmax(T, S, r, t, s_lim)
      analytical inverses: the |Q| that gives drawdown s_lim at r.
  IterLog(path).add_run(...)/.set(...)/.save(): iterate_log.json read by scripts/check_iterate.py.
"""
from __future__ import annotations

import math
import shutil
import sys
from pathlib import Path
from typing import Callable

import numpy as np

# The run helpers live in skills_v2/tools/mf6_run.py (shared by every skill); re-exported here under
# their old names: run_mf6, fresh_files, RunResult, Runner, RunFailed, IterLog, run_parallel,
# bisect_limit, BracketError, scan, is_monotone, check_active.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from mf6_run import (NORMAL, BracketError, IterLog, RunFailed, RunResult, Runner, _feasible,  # noqa: E402,F401
                     _jsonable, bisect_limit, check_active, fresh_files, is_monotone, run_mf6, run_parallel,
                     scan)


# ------------------------------------------------------------------------------ derivatives
def jacobian(f: Callable, p, rel_step=0.01, central=True, log_params=False) -> np.ndarray:
    """dF/dp (or dF/dlog10 p with log_params) by finite differences, step = rel_step * |p|.

    PITFALL (P2): the step must change the outputs by much more than the solver closure
    (dvclose); rel_step 1e-6 with dvclose 1e-4 gives noise, not derivatives.
    """
    p = np.asarray(p, float)
    f0 = None if central else np.asarray(f(p), float)
    cols = []
    for j in range(p.size):
        if log_params:
            h = rel_step / math.log(10)          # step in log10 units with the same relative size
            up, dn = p.copy(), p.copy()
            up[j] = p[j] * 10 ** h
            dn[j] = p[j] * 10 ** (-h)
            dx = 2 * h if central else h
        else:
            h = rel_step * max(abs(p[j]), 1e-12)
            up, dn = p.copy(), p.copy()
            up[j] += h
            dn[j] -= h
            dx = 2 * h if central else h
        fu = np.asarray(f(up), float)
        fd = np.asarray(f(dn), float) if central else f0
        cols.append((fu - fd) / dx)
    return np.column_stack(cols)


def _jac_abs(fun: Callable, x, h) -> np.ndarray:
    """Central-difference Jacobian with absolute steps h (per parameter)."""
    cols = []
    for j in range(x.size):
        up, dn = x.copy(), x.copy()
        up[j] += h[j]
        dn[j] -= h[j]
        cols.append((np.asarray(fun(up), float) - np.asarray(fun(dn), float)) / (2 * h[j]))
    return np.column_stack(cols)


def sensitivities(f: Callable, p, names, sigma=1.0, rel_step=0.01) -> dict:
    """Dimensionless scaled sensitivities dss_ij = dy_i/dp_j * p_j / sigma_i and composite css_j."""
    p = np.asarray(p, float)
    J = jacobian(f, p, rel_step=rel_step, central=True)
    sig = np.broadcast_to(np.asarray(sigma, float), (J.shape[0],))
    dss = J * p[None, :] / sig[:, None]
    css = np.sqrt(np.mean(dss ** 2, axis=0))
    order = list(np.argsort(-css))
    return {"names": list(names), "p": p, "J": J, "dss": dss, "css": css,
            "rank": [names[i] for i in order], "rel_step": rel_step}


def step_scan(f: Callable, p, j, steps, out_index=None) -> list:
    """Central-difference derivative of f (or f[out_index]) w.r.t. p[j] for each relative step."""
    p = np.asarray(p, float)
    res = []
    for s in steps:
        h = s * abs(p[j])
        up, dn = p.copy(), p.copy()
        up[j] += h
        dn[j] -= h
        d = (np.asarray(f(up), float) - np.asarray(f(dn), float)) / (2 * h)
        res.append((s, d if out_index is None else float(np.atleast_1d(d)[out_index])))
    return res


# ------------------------------------------------------------------------------ least squares
def fit(resid: Callable, p0, names, log_params=True, sigma=None, rel_step=0.01, cond_max=1e3, **kw) -> dict:
    """Weighted least squares: minimise sum((resid(p)/sigma)^2).

    resid(p) -> simulated - observed (array, natural units). log_params: optimise log10(p)
    (positive parameters such as K; details.md P12). Extra kw go to scipy.optimize.least_squares
    (default diff_step = rel_step: PITFALL P2, scipy's default 1.5e-8 is below the solver noise).
    Returns p (natural), ci95 [(lo, hi)], se_log10 (or se), corr, cond, identifiable, residuals,
    ssr, s (standard error of regression), n, k, nfev, success, message.
    """
    from scipy import optimize, stats
    p0 = np.asarray(p0, float)
    sig = 1.0 if sigma is None else np.asarray(sigma, float)
    tr = (lambda x: 10 ** x) if log_params else (lambda x: x)
    x0 = np.log10(p0) if log_params else p0
    fun = lambda x: np.asarray(resid(tr(x)), float) / sig          # noqa: E731
    kw.setdefault("diff_step", rel_step)
    kw.setdefault("x_scale", 1.0)
    r = optimize.least_squares(fun, x0, **kw)
    x = r.x
    e = fun(x)
    n, k = e.size, x.size
    # Jacobian at the optimum by central differences (more accurate than the optimiser's 2-point one)
    # step: rel_step of p (log10 units: rel_step / ln 10, so both cases change p by the same fraction)
    hx = np.full(k, rel_step / math.log(10)) if log_params else rel_step * np.maximum(abs(x), 1e-12)
    J = _jac_abs(fun, x, hx)
    ssr = float(e @ e)
    dof = max(n - k, 1)
    s2 = ssr / dof
    if sigma is not None:
        s2_used = 1.0               # known sigma: chi-square scale 1 (s2 reported for comparison)
    else:
        s2_used = s2
    sv = np.linalg.svd(J, compute_uv=False)
    cond = float(sv[0] / sv[-1]) if sv[-1] > 0 else float("inf")
    zero_col = bool(np.any(np.linalg.norm(J, axis=0) <= 1e-12 * max(np.linalg.norm(J), 1e-300)))
    try:
        cov = s2_used * np.linalg.inv(J.T @ J)
        se = np.sqrt(np.clip(np.diag(cov), 0, None))
        corr = cov / np.outer(se, se)
    except np.linalg.LinAlgError:
        cov = np.full((k, k), np.inf)
        se = np.full(k, np.inf)
        corr = np.full((k, k), np.nan)
    tq = float(stats.t.ppf(0.975, dof)) if sigma is None else 1.959964
    lo, hi = tr(x - tq * se), tr(x + tq * se)
    return {"names": list(names), "p": tr(x), "x": x, "log_params": log_params, "se": se, "cov": cov,
            "ci95": list(zip(lo, hi)), "corr": corr, "cond": cond, "singular_values": sv,
            "identifiable": bool(cond <= cond_max and not zero_col and np.all(np.isfinite(se))),
            "residuals": e * sig, "weighted_residuals": e, "ssr": ssr, "s": math.sqrt(s2), "n": n, "k": k,
            "nfev": int(r.nfev), "success": bool(r.success), "message": r.message, "J": J}


def multistart(resid: Callable, starts, names, **fit_kw) -> list:
    """fit() from each start; returns the fits sorted by ssr (best first). Different end points with
    similar ssr = non-unique answer; with larger ssr = local minima (details.md P3)."""
    out = []
    for s in starts:
        try:
            out.append(fit(resid, s, names, **fit_kw) | {"start": list(np.asarray(s, float))})
        except RunFailed as e:
            out.append({"start": list(s), "ssr": float("inf"), "error": str(e)[:200]})
    return sorted(out, key=lambda d: d["ssr"])


# ------------------------------------------------------------------------------ analytical inverses
def thiem_qmax(T, R, r, s_lim):
    """Confined steady (Thiem): |Q| giving drawdown s_lim at r with zero drawdown at R."""
    return 2 * math.pi * T * s_lim / math.log(R / r)


def dupuit_qmax(K, h0, R, r, s_lim):
    """Unconfined steady (Dupuit-Thiem): |Q| with h(R) = h0 and h(r) = h0 - s_lim (h above the base)."""
    return math.pi * K * (h0 ** 2 - (h0 - s_lim) ** 2) / math.log(R / r)


def theis_qmax(T, S, r, t, s_lim):
    """Confined transient (Theis): |Q| giving drawdown s_lim at r and time t."""
    from scipy.special import exp1
    return 4 * math.pi * T * s_lim / exp1(r * r * S / (4 * T * t))


# ------------------------------------------------------------------------------ self-test
def _test(exe: str) -> int:
    import tempfile
    import flopy
    nbad = 0

    def ok(name, cond, detail=""):
        nonlocal nbad
        nbad += not cond
        print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))

    # pure-python parts
    r = bisect_limit(lambda q: q ** 2, 0.0, 10.0, 2.0, 1e-6)
    ok("bisect_limit max of q^2 <= 2", abs(r["x"] - math.sqrt(2)) <= 1e-6 and r["x"] <= math.sqrt(2), f"{r['x']:.8f}")
    r = bisect_limit(lambda q: 1 / q, 10.0, 0.1, 0.5, 1e-6, sense="<=")
    ok("bisect_limit min of 1/q <= 0.5", abs(r["x"] - 2.0) <= 1e-6 and r["x"] >= 2.0, f"{r['x']:.8f}")
    try:
        bisect_limit(lambda q: -(q - 5) ** 2 + 10, 0.0, 10.0, 5.0, 1e-3)
        ok("BracketError on a non-monotone bracket", False)
    except BracketError:
        ok("BracketError on a non-monotone bracket", True)
    ok("is_monotone", is_monotone([1, 2, 3], [1, 2, 2]) == 1 and is_monotone([1, 2, 3], [1, 3, 2]) == 0)
    rng = np.random.default_rng(0)
    xo = np.linspace(0, 1, 8)
    yo = 3.0 * np.exp(-xo / 0.5) + rng.normal(0, 0.01, xo.size)
    f = fit(lambda p: p[0] * np.exp(-xo / p[1]) - yo, [1.0, 1.0], ["a", "L"], sigma=0.01)
    ok("fit recovers a, L within the 95 % CI", all(lo <= t <= hi for (lo, hi), t in zip(f["ci95"], [3.0, 0.5])),
       f"p={f['p']}, ci={f['ci95']}")
    # MF6 parts: stale output after a failed run
    ws = Path(tempfile.mkdtemp(prefix="tools_iterate_"))
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-8, inner_dvclose=1e-10)
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(g, nrow=1, ncol=11, delr=10.0, delc=1.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfic(g, strt=5.0)
    flopy.mf6.ModflowGwfnpf(g, k=10.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 5.0], [(0, 0, 10), 5.0]])
    flopy.mf6.ModflowGwfrcha(g, recharge=1e-3)
    flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])

    def apply(s, p):
        m = s.get_model("gwf")
        m.npf.k.set_data(p["k"])
        return [m.npf]

    def read(w):
        return {"hmax": float(flopy.utils.HeadFile(str(Path(w) / "gwf.hds")).get_data().max())}

    R = Runner(sim, apply, read, exe, outputs=["gwf.hds"])
    h1 = R.run({"k": 10.0})["hmax"]
    h2 = R.run({"k": 20.0})["hmax"]
    ok("Runner changes K between runs", abs((h1 - 5) / (h2 - 5) - 2.0) < 1e-6, f"mound {h1 - 5:.5f} vs {h2 - 5:.5f}")
    try:
        R.run({"k": -1.0})
        ok("Runner raises on a failed run", False)
    except RunFailed:
        ok("Runner raises on a failed run", True)
    shutil.rmtree(ws, ignore_errors=True)
    print(f"tools_iterate self-test: {'PASS' if not nbad else 'FAIL'}")
    return 1 if nbad else 0


if __name__ == "__main__":
    import argparse
    import sys
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--exe", default=str(Path(__file__).resolve().parents[2] / ".bin" / "mf6"))
    a = ap.parse_args()
    if a.test:
        sys.exit(_test(a.exe))
    print(__doc__)
