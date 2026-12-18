"""Search for the input (pumping rate, K, ...) at which a model output reaches a target, within a time budget.
After EVERY model run the best value so far goes into answer.json (validated), so a timeout still leaves a
usable answer. Every run is logged to search_log.json and printed.

    import sys; sys.path.insert(0, "<repo>/skills_v2/tools"); from search import find_limit, find_root

    def fen_drawdown(q):                       # x -> build + run the model -> one number
        build_and_run(q)                       # your code; raise if MF6 fails
        return drawdown(ws, 2525, 2125, t0=1.0, t1=181.0)
    r = find_limit(fen_drawdown, x_ok=0.0, x_bad=30000.0, limit=0.25, xtol=20.0, budget_s=3000,
                   ws=WS, answer_key="Q_max_L_per_s", to_answer=lambda q: q / 86.4)
    # largest feasible x (g <= limit); r["x"] is ALWAYS the feasible end of the bracket (iterate-builder P10)

    r = find_root(f, lo, hi, target=0.0, xtol=1e-3, budget_s=600, ws=WS, answer_key="K_m_per_d")
    # f(x) = target by bracketing + Illinois regula falsi (secant steps, bisection safeguard)

f may return (value, {"other_key": number, ...}): those keys are written with the best x (e.g. the depletion
at the maximum rate). Bisection logic assumes a monotone response between the ends: scan first when the
response may turn (iterate-builder P4). xtol: no finer than the grid allows (iterate-builder P5).
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

__all__ = ["find_limit", "find_root", "SearchBudget"]


class SearchBudget(RuntimeError):
    """Raised inside the loop when the time budget does not allow another run (caught: the best is returned)."""


class _Session:
    def __init__(self, f, ws, answer_key, to_answer, answer_file, budget_s, max_evals, log_name, label):
        self.f, self.t0 = f, time.time()
        self.ws = Path(ws) if ws is not None else None
        self.key, self.to_answer = answer_key, (to_answer or (lambda x: x))
        self.file = answer_file or "answer.json"
        self.budget, self.max_evals = budget_s, max_evals
        self.hist, self.label = [], label
        self.log = (self.ws / log_name) if self.ws is not None else None

    def left(self):
        return math.inf if self.budget is None else self.budget - (time.time() - self.t0)

    def eval(self, x):
        if len(self.hist) >= self.max_evals:
            raise SearchBudget(f"max_evals = {self.max_evals} reached")
        if self.hist and self.budget is not None:
            # v2.7 (step 2b G3: runs killed at the time limit): the next run is expected to take as long as the
            # slowest of the mean and the last run (runs slow down near a sharp threshold)
            mean = sum(h["seconds"] for h in self.hist) / len(self.hist)
            need = max(mean, self.hist[-1]["seconds"])
            if need > self.left():
                raise SearchBudget(f"{self.left():.0f} s left < {need:.0f} s expected for the next run")
        t = time.time()
        out = self.f(x)
        extra = {}
        if isinstance(out, tuple):
            out, extra = out[0], dict(out[1] or {})
        y = float(out)
        if not math.isfinite(y):
            raise ValueError(f"f({x}) = {y}: not a finite number")
        rec = {"i": len(self.hist), "x": float(x), "f": y, "seconds": round(time.time() - t, 3), "extra": extra}
        self.hist.append(rec)
        return y, rec

    def report(self, rec, best, bracket, note=""):
        lo, hi = bracket if bracket else (math.nan, math.nan)
        left = "" if self.budget is None else f", {self.left():.0f} s left"
        print(f"[{self.label}] run {rec['i'] + 1}: x = {rec['x']:.8g} -> {rec['f']:.8g}{note} | bracket "
              f"[{lo:.8g}, {hi:.8g}] | best x = {best['x']:.8g}{left}", flush=True)
        self.save(best, "running")

    def save(self, best, status):
        if self.log is not None:
            self.log.write_text(json.dumps({"label": self.label, "status": status, "best": best,
                                            "runs": self.hist}, indent=1, default=float))
        if self.key and self.ws is not None and best is not None:
            import answer as A
            v = float(self.to_answer(best["x"]))
            vals = {self.key: v}
            vals.update(best.get("extra") or {})
            # v2.7: write_answer refuses a value no reading gives; the searched input is stated as computed
            A.note_provenance(self.ws, self.key, [], value=v, file=self.file,
                              computed=f"search.py {self.label}: the searched input x = {best['x']:.10g} (best of "
                                       f"{len(self.hist)} runs, {status}), converted by to_answer")
            try:
                A.write_answer(self.ws, vals, file=self.file)
            except A.UntracedAnswer:
                # an "extra" value f returned that no answer.py reading gives: stated as computed by the search
                # function at the best x (the finish check then asks about it), so the search keeps its answer.json
                for k, v in (best.get("extra") or {}).items():
                    if not isinstance(v, A.Reading):
                        A.note_provenance(self.ws, k, [], value=float(v), file=self.file,
                                          computed=f"search.py {self.label}: returned by the search function at "
                                                   f"x = {best['x']:.10g} (not a recorded answer.py reading)")
                if not getattr(self, "_untraced_said", False):
                    print(f"[{self.label}] extra values {sorted(best.get('extra') or {})} are not answer.py readings: "
                          "noted as computed in the provenance (read them with answer.py inside the function to "
                          "keep their provenance)", flush=True)
                    self._untraced_said = True
                A.write_answer(self.ws, vals, file=self.file)


def _step(a, b, ha, hb, tol):
    """Regula falsi point between a and b, at least tol/2 from both ends (so the bracket always shrinks below
    tol); bisection if the secant leaves the bracket."""
    x = (a * hb - b * ha) / (hb - ha) if hb != ha else 0.5 * (a + b)
    lo, hi = min(a, b), max(a, b)
    if not (lo < x < hi):
        return 0.5 * (a + b)
    d = 0.5 * tol
    if hi - lo <= 2 * d:
        return 0.5 * (a + b)
    return min(max(x, lo + d), hi - d)


def find_limit(g, x_ok, x_bad, limit, sense="<=", xtol=None, rtol=1e-3, budget_s=None, ws=None, answer_key=None,
               to_answer=None, answer_file=None, max_evals=60, expand=4, g_ok=None, g_bad=None):
    """Largest (or smallest) x whose output g(x) stays within `limit`: feasible means g <= limit (sense "<=")
    or g >= limit (">="). x_ok must be feasible and x_bad infeasible (x_bad may be below x_ok to find a
    minimum, e.g. the smallest dewatering rate). If x_bad is still feasible the bracket is pushed outward
    `expand` times (doubling the distance). Stops when |x_bad - x_ok| <= max(xtol, rtol*|x_ok|), after
    max_evals runs, or when the next run would exceed budget_s. g_ok / g_bad: already known values (skip runs).
    Returns dict x (feasible end), g_x, x_beyond (infeasible end), g_beyond, n_runs, status, history."""
    if sense not in ("<=", ">="):
        raise ValueError('sense must be "<=" or ">="')
    feas = (lambda v: v <= limit) if sense == "<=" else (lambda v: v >= limit)
    h = (lambda v: v - limit) if sense == "<=" else (lambda v: limit - v)        # h <= 0 <=> feasible
    S = _Session(g, ws, answer_key, to_answer, answer_file, budget_s, max_evals, "search_log.json", "find_limit")
    best, beyond, status = None, None, "converged"
    a, b = float(x_ok), float(x_bad)
    try:
        if g_ok is None:
            ga, rec = S.eval(a)
        else:
            ga, rec = float(g_ok), {"i": -1, "x": a, "f": float(g_ok), "seconds": 0.0, "extra": {}}
        if not feas(ga):
            raise ValueError(f"x_ok = {a} is not feasible: g = {ga} vs limit {limit} ({sense})")
        best = {"x": a, "g": ga, "extra": rec["extra"]}
        if rec["i"] >= 0:
            S.report(rec, best, (a, b), " (feasible)")
        if g_bad is None:
            gb, rec = S.eval(b)
            S.report(rec, best, (a, b), " (feasible)" if feas(gb) else " (infeasible)")
        else:
            gb = float(g_bad)
        n = 0
        while feas(gb):
            best = {"x": b, "g": gb, "extra": rec["extra"]}
            a, ga = b, gb
            if n >= expand:
                raise ValueError(f"no infeasible x found up to {b}: widen x_bad")
            b = a + 2.0 * (b - float(x_ok))
            gb, rec = S.eval(b)
            n += 1
            S.report(rec, best, (a, b), " (feasible)" if feas(gb) else " (infeasible, bracket found)")
        beyond = {"x": b, "g": gb}
        ha, hb, side = h(ga), h(gb), 0
        while True:
            tol = max(xtol or 0.0, rtol * max(abs(a), abs(b)))
            if abs(b - a) <= tol or ha == 0.0:
                break
            x = _step(a, b, ha, hb, tol)                   # regula falsi on h (Illinois: see below)
            gx, rec = S.eval(x)
            hx = h(gx)
            if hx <= 0:
                a, ga, ha = x, gx, hx
                best = {"x": a, "g": ga, "extra": rec["extra"]}
                if side == 1:
                    hb *= 0.5                              # b kept twice: halve its weight (Illinois)
                side = 1
                S.report(rec, best, (a, b), " (feasible)")
            else:
                b, gb, hb = x, gx, hx
                beyond = {"x": b, "g": gb}
                if side == -1:
                    ha *= 0.5
                side = -1
                S.report(rec, best, (a, b), " (infeasible)")
    except SearchBudget as e:
        status = f"stopped: {e}"
    res = {"x": best["x"], "g_x": best["g"], "x_beyond": beyond["x"] if beyond else None,
           "g_beyond": beyond["g"] if beyond else None, "n_runs": len(S.hist), "status": status,
           "seconds": round(time.time() - S.t0, 1), "history": S.hist}
    S.save(best, status)
    print(f"[find_limit] {status}: x = {res['x']:.8g} (g = {res['g_x']:.8g}, feasible), one step beyond "
          f"x = {res['x_beyond']} (g = {res['g_beyond']}); {res['n_runs']} runs, {res['seconds']} s", flush=True)
    return res


def find_root(f, lo, hi, target=0.0, xtol=None, ftol=None, rtol=1e-6, budget_s=None, ws=None, answer_key=None,
              to_answer=None, answer_file=None, max_evals=60, expand=4):
    """x in [lo, hi] with f(x) = target (f continuous, sign change of f - target between lo and hi; if there is
    none, the interval is pushed outward `expand` times on the side where |f - target| is smaller). Secant
    steps (Illinois) with a bisection safeguard. Stops when the bracket < max(xtol, rtol*|x|), |f - target| <=
    ftol, after max_evals runs or before exceeding budget_s. The best x (smallest |f - target|) is written to
    answer.json after every run. Returns dict x, f_x, bracket, n_runs, status, history."""
    S = _Session(f, ws, answer_key, to_answer, answer_file, budget_s, max_evals, "search_log.json", "find_root")
    best, status = None, "converged"
    a, b = float(lo), float(hi)

    def upd(rec):
        nonlocal best
        if best is None or abs(rec["f"] - target) < abs(best["f"] - target):
            best = {"x": rec["x"], "f": rec["f"], "extra": rec["extra"]}

    try:
        fa, ra = S.eval(a)
        upd(ra)
        S.report(ra, best, (a, b))
        fb, rb = S.eval(b)
        upd(rb)
        S.report(rb, best, (a, b))
        n = 0
        while (fa - target) * (fb - target) > 0:
            if n >= expand:
                raise ValueError(f"f - target has the same sign at {a} and {b}: give a bracket around the root")
            w = b - a
            if abs(fa - target) < abs(fb - target):
                b, fb = a, fa
                a = a - w
                fa, r = S.eval(a)
            else:
                a, fa = b, fb
                b = b + w
                fb, r = S.eval(b)
            upd(r)
            n += 1
            S.report(r, best, (a, b), " (expanding)")
        ha, hb, side = fa - target, fb - target, 0
        while True:
            if ftol is not None and abs(best["f"] - target) <= ftol:
                break
            tol = max(xtol or 0.0, rtol * max(abs(a), abs(b)))
            if abs(b - a) <= tol or ha == 0.0 or hb == 0.0:
                break
            x = _step(a, b, ha, hb, tol)
            fx, r = S.eval(x)
            upd(r)
            hx = fx - target
            if hx == 0.0:
                a = b = x
                S.report(r, best, (a, b))
                break
            if hx * ha < 0:                                # root between a and x: x replaces b
                b, fb, hb = x, fx, hx
                if side == -1:
                    ha *= 0.5
                side = -1
            else:
                a, fa, ha = x, fx, hx
                if side == 1:
                    hb *= 0.5
                side = 1
            S.report(r, best, (a, b))
    except SearchBudget as e:
        status = f"stopped: {e}"
    res = {"x": best["x"], "f_x": best["f"], "bracket": (a, b), "n_runs": len(S.hist), "status": status,
           "seconds": round(time.time() - S.t0, 1), "history": S.hist}
    S.save(best, status)
    print(f"[find_root] {status}: x = {res['x']:.10g}, f(x) = {res['f_x']:.8g} (target {target}); bracket "
          f"[{a:.10g}, {b:.10g}]; {res['n_runs']} runs, {res['seconds']} s", flush=True)
    return res


if __name__ == "__main__":
    print(__doc__)
