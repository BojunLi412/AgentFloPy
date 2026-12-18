"""Run MODFLOW 6 repeatedly from Python and trust only fresh, normally terminated output.
Tested on MF6 6.8.1 / flopy 3.11.0 (from iterate-builder/tools_iterate.py, which re-exports these
names; evidence: iterate-builder/details.md P1, P4, P6, P8, P10). Tests: skills_v2/tools/test_mf6_read.py.

Index: function -> returns
  run_mf6(ws, exe, outputs=(), timeout=None) -> RunResult(ok, normal, seconds, t_start, fresh, tail, stale)
      one MF6 run in ws (subprocess); ok = "Normal termination" in a mfsim.lst written by THIS run and
      every file in `outputs` rewritten by this run (mtime >= start, file-system clock). Never read
      outputs if not ok (a convergence failure writes FRESH unconverged heads; an input error leaves
      the previous run's files in place).
  fresh_files(ws, outputs, t_start) -> files of outputs that are missing or older than t_start (stale)
  Runner(sim, apply, read, exe, outputs, ws=None, log=None, write_all=False, tag=None)
      .run(params) -> dict: apply(sim, params) changes flopy data and returns the packages it changed;
      only those are rewritten (flopy set_data changes memory only). read(ws) -> dict. Raises
      RunFailed, never returns stale numbers. Each run is appended to log (IterLog).
      .clone(ws) -> a Runner on a COPY of the workspace (one workspace per parallel worker).
  run_parallel(runners, params_list, max_workers=None) -> results in input order, one Runner per thread
  bisect_limit(g, x_ok, x_bad, limit, xtol, sense="<=") -> dict x (feasible end, never the midpoint),
      x_beyond, g_x, g_beyond, n_runs, history, monotone; BracketError if the ends are not one
      feasible and one infeasible (raise_on_bracket=False: "error" key instead)
  scan(g, xs) -> (xs, ys); is_monotone(xs, ys, tol=0) -> +1 / -1 / 0
  check_active(g_x, g_beyond, limit, gtol, sense="<=") -> (ok, text): constraint active at the answer
      and violated one step beyond
  IterLog(path, kind, **meta).add_run(...)/.set(...)/.save(): iterate_log.json (iterate-builder
      scripts/check_iterate.py reads it)

Usage:
    import sys; sys.path.insert(0, "<repo>/skills_v2/tools"); from mf6_run import *
    r = run_mf6("ws", ".bin/mf6", outputs=["gwf.hds"]);  assert r.ok, r.tail
"""
from __future__ import annotations

import json
import math
import shutil
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np

__all__ = ["NORMAL", "RunFailed", "BracketError", "RunResult", "fresh_files", "run_mf6", "IterLog", "Runner",
           "run_parallel", "bisect_limit", "scan", "is_monotone", "check_active"]

NORMAL = "Normal termination of simulation"


class RunFailed(RuntimeError):
    """An MF6 run did not terminate normally or did not rewrite its output files."""


class BracketError(ValueError):
    """Bisection ends are not one feasible and one infeasible point."""


# ------------------------------------------------------------------------------ one run
@dataclass
class RunResult:
    ok: bool
    normal: bool
    seconds: float
    t_start: float
    fresh: bool
    tail: str = ""
    stale: list = field(default_factory=list)


def fresh_files(ws, outputs, t_start) -> list:
    """Files of `outputs` (relative to ws) that are missing or older than t_start (stale)."""
    bad = []
    for f in outputs:
        p = Path(ws) / f
        if not p.exists() or p.stat().st_mtime < t_start:
            bad.append(str(f))
    return bad


def run_mf6(ws, exe, outputs=(), timeout=None) -> RunResult:
    """Run MF6 in ws. ok only if THIS run wrote 'Normal termination' and rewrote every output file."""
    ws = Path(ws)
    lst = ws / "mfsim.lst"
    # Timestamps: compare with a marker file written in ws (the FILE SYSTEM clock: on NFS the server
    # clock can differ from time.time() on this node).
    marker = ws / ".iterate_run_start"
    marker.write_text(str(time.time()))
    t_fs = marker.stat().st_mtime
    t0 = time.time()
    p = subprocess.run([str(exe)], cwd=ws, capture_output=True, text=True, timeout=timeout)
    dt = time.time() - t0
    out = p.stdout + p.stderr
    normal = lst.exists() and lst.stat().st_mtime >= t_fs and NORMAL in lst.read_text(errors="replace")[-4000:]
    stale = fresh_files(ws, outputs, t_fs)
    return RunResult(normal and not stale, normal, dt, t0, not stale, "\n".join(out.splitlines()[-15:]), stale)


# ------------------------------------------------------------------------------ log
class IterLog:
    """iterate_log.json: every run (params, ok, outputs) and the result; read by check_iterate.py."""

    def __init__(self, path, kind="", **meta):
        self.path = Path(path)
        self.data = {"kind": kind, "meta": meta, "runs": [], "result": {}}

    def add_run(self, params, res: RunResult | None, outputs=None, ws=None, tag=None):
        self.data["runs"].append({"tag": tag,
            "i": len(self.data["runs"]), "params": _jsonable(params), "ws": str(ws) if ws else None,
            "normal": bool(res.normal) if res else None, "fresh": bool(res.fresh) if res else None,
            "stale": list(res.stale) if res else [], "seconds": round(res.seconds, 4) if res else None,
            "outputs": _jsonable(outputs)})

    def set(self, **kw):
        self.data["result"].update(_jsonable(kw))

    def save(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(json.dumps(self.data, indent=1))
        return self.path


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return _jsonable(x.tolist())
    if isinstance(x, (np.floating, float)):
        v = float(x)
        return v if math.isfinite(v) else str(v)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


# ------------------------------------------------------------------------------ runner
class Runner:
    """run(params) -> outputs for a flopy simulation that is BUILT ONCE and changed in place.

    apply(sim, params) -> iterable of flopy packages it changed (each is rewritten with .write()).
    read(ws) -> dict of outputs (use skills_v2/tools/mf6_read.py functions inside).
    outputs: output files (relative to ws) that every run must rewrite (head/budget/conc files).
    """

    def __init__(self, sim, apply: Callable, read: Callable, exe, outputs=(), ws=None, log: IterLog | None = None,
                 write_all=False, tag=None):
        self.sim, self.apply, self.read, self.exe = sim, apply, read, str(exe)
        self.outputs, self.log, self.write_all, self.tag = tuple(outputs), log, write_all, tag
        if ws is not None:
            sim.set_sim_path(str(ws))
        self.ws = Path(sim.sim_path)
        self.ws.mkdir(parents=True, exist_ok=True)
        sim.write_simulation(silent=True)
        self.nruns, self.seconds = 0, 0.0

    def run(self, params: dict) -> dict:
        t0 = time.time()
        pkgs = list(self.apply(self.sim, params) or [])
        if self.write_all:
            self.sim.write_simulation(silent=True)
        else:
            # PITFALL (P8): flopy set_data changes memory only; MF6 reads the FILE. Rewrite each
            # changed package, else every run repeats the first answer.
            for p in pkgs:
                p.write()
        res = run_mf6(self.ws, self.exe, self.outputs)
        out = None
        if res.ok:
            out = self.read(self.ws)
        if self.log is not None:
            self.log.add_run(params, res, out, self.ws, self.tag)
        self.nruns += 1
        self.seconds += time.time() - t0
        if not res.ok:
            # PITFALL (P1): a failed run leaves the previous run's head/conc files in place.
            raise RunFailed(f"run {self.nruns} params={params}: normal={res.normal} stale={res.stale}\n{res.tail}")
        return out

    def clone(self, ws) -> "Runner":
        """A Runner on a copy of this workspace (for parallel runs: one workspace per worker)."""
        ws = Path(ws)
        if ws.exists():
            shutil.rmtree(ws)
        shutil.copytree(self.ws, ws)
        import flopy
        sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), exe_name=self.exe, verbosity_level=0)
        r = Runner.__new__(Runner)
        r.sim, r.apply, r.read, r.exe = sim, self.apply, self.read, self.exe
        r.outputs, r.log, r.write_all, r.tag = self.outputs, None, self.write_all, self.tag
        r.ws, r.nruns, r.seconds = ws, 0, 0.0
        return r


def run_parallel(runners: list, params_list: list, max_workers=None) -> list:
    """Evaluate params_list with one Runner (one WORKSPACE) per worker thread; results in input order."""
    from concurrent.futures import ThreadPoolExecutor
    from queue import Queue
    pool = Queue()
    for r in runners:
        pool.put(r)

    def one(p):
        r = pool.get()
        try:
            return r.run(p)
        finally:
            pool.put(r)

    with ThreadPoolExecutor(max_workers=max_workers or len(runners)) as ex:
        return list(ex.map(one, params_list))


# ------------------------------------------------------------------------------ bisection
def _feasible(v, limit, sense):
    return v <= limit if sense == "<=" else v >= limit


def bisect_limit(g: Callable, x_ok: float, x_bad: float, limit: float, xtol: float, sense="<=",
                 g_ok=None, g_bad=None, max_iter=60, raise_on_bracket=True) -> dict:
    """Bisection for the feasible/infeasible boundary of g(x) {sense} limit.

    x_ok must be feasible, x_bad infeasible (any order: x_bad > x_ok finds a MAXIMUM, x_bad < x_ok a
    MINIMUM). The answer x is always on the FEASIBLE side; x_beyond = the infeasible point at most
    xtol further. Precision: |x_beyond - x| <= xtol (in x units; state it with the answer).
    """
    hist = []
    if g_ok is None:
        g_ok = g(x_ok)
    hist.append((x_ok, g_ok))
    if g_bad is None:
        g_bad = g(x_bad)
    hist.append((x_bad, g_bad))
    if not _feasible(g_ok, limit, sense) or _feasible(g_bad, limit, sense):
        msg = (f"need g(x_ok) {sense} {limit} and g(x_bad) violating it: "
               f"g({x_ok:g}) = {g_ok:g}, g({x_bad:g}) = {g_bad:g}. Scan first (iterate-builder details.md P4).")
        if raise_on_bracket:
            raise BracketError(msg)
        return {"x": x_ok, "x_beyond": x_bad, "g_x": g_ok, "g_beyond": g_bad, "xtol": xtol, "limit": limit,
                "sense": sense, "n_runs": len(hist), "history": hist, "monotone": False, "error": msg}
    a, b, ga, gb = x_ok, x_bad, g_ok, g_bad
    it = 0
    while abs(b - a) > xtol and it < max_iter:
        m = 0.5 * (a + b)
        gm = g(m)
        hist.append((m, gm))
        if _feasible(gm, limit, sense):
            a, ga = m, gm
        else:
            b, gb = m, gm
        it += 1
    xs = np.array([h[0] for h in hist])
    ys = np.array([h[1] for h in hist])
    return {"x": a, "x_beyond": b, "g_x": ga, "g_beyond": gb, "xtol": xtol, "limit": limit, "sense": sense,
            "n_runs": len(hist), "history": hist, "monotone": is_monotone(xs, ys) != 0}


def scan(g: Callable, xs) -> tuple[np.ndarray, np.ndarray]:
    xs = np.asarray(list(xs), float)
    return xs, np.array([g(x) for x in xs])


def is_monotone(xs, ys, tol=0.0) -> int:
    """+1 non-decreasing, -1 non-increasing, 0 neither (tol: allowed wiggle in y units)."""
    o = np.argsort(xs)
    d = np.diff(np.asarray(ys, float)[o])
    if np.all(d >= -tol):
        return 1
    if np.all(d <= tol):
        return -1
    return 0


def check_active(g_x, g_beyond, limit, gtol, sense="<=") -> tuple[bool, str]:
    """Constraint active at the answer and violated one bisection step beyond it."""
    act = abs(g_x - limit) <= gtol and _feasible(g_x, limit, sense)
    beyond = not _feasible(g_beyond, limit, sense)
    txt = (f"g(x) = {g_x:.6g} vs limit {limit:g} (|diff| {abs(g_x - limit):.3g} <= gtol {gtol:g}: {act}); "
           f"g(x_beyond) = {g_beyond:.6g} violates: {beyond}")
    return act and beyond, txt
