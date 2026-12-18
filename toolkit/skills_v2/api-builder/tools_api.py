"""Helpers for driving MODFLOW 6 through its shared library (libmf6, BMI/XMI) with modflowapi.
Tested on MF6 6.8.1 (libmf6.so) / modflowapi 1.0.1 / xmipy 1.5.0 / flopy 3.11.0 by
`python tools_api.py --test [--lib LIB] [--exe MF6]` (reproduces every pitfall number of details.md that
is not a template mode) and by scripts/selftest.py.

  find_libmf6(lib=None, exe=None) -> str        libmf6.so: --lib, else next to the mf6 executable, else <repo>/.bin
  open_api(lib, ws) -> ModflowApi               initialized, working_directory = ws (P12: checks mfsim.nam FIRST;
                                                an MF6 input error inside initialize() ends the Python process)
  address(api, var, model, pkg="") -> str      "MODEL/PKG/VAR", upper case, and KeyError (with the package's
                                                variable names) if MF6 6.8.1 has no such variable (P14)
  live(api, var, model, pkg="") -> ndarray      get_value_ptr: a LIVE view of MF6 memory; writes reach MF6 (P2)
  x_index(api, model, cellid, shape) -> int     0-based index of a (layer, row, col) cell in MODEL/X: the
                                                REDUCED node (IDOMAIN <= 0 cells are not in X) (P4)
  nodelist0(api, model, pkg) -> ndarray         a package's NODELIST as 0-based X indices (MF6 stores 1-based) (P4)
  set_k(api, model, k11, k22, k33, nodes=None)  change K during a run: also flags NODEKCHANGE / KCHANGEPER /
                                                KCHANGESTP, else MF6 keeps the initial conductances (P16)
  solve_step(api, sid, maxiter, on_converged=None) -> (converged, iters, evals)
      outer iterations of one solution; after every CONVERGED solve, on_converged() -> True accepts
      the step, False means "I changed a stress: keep iterating" (custom convergence, P9)
  ApiLog(ws, mode, **meta)                      WS/api_log.json + WS/api_final_x.npy; read by scripts/check_api.py
      .step(**values) one dict per time step (t0, t1, dt, converged, budget={pkg: m3/d}, ...);
      .series(pkg, address, field, cells, term) declares an API-set stress; .final(api, model) saves X in
      memory BEFORE finalize; .save(finalized=...)
  write_back_ts(sim, model, pname, cellids, times, values, ws) rewrites a WEL/RCH/... list package so its
      value comes from a STEPWISE time series of the applied values: the files then re-run to the API
      result with the plain mf6 executable (P5)
  replay(ws, exe, tmp=None) -> dict             copy WS (inputs only), run mf6 there, compare every head
      record with WS: max_dh, nrec, normal (the check that the files reproduce the API run)
  lst_discrepancy(lst) -> list of PERCENT DISCREPANCY values; lst_rate_balance(lst) -> [(TOTAL IN, IN - OUT)]
      rates per budget table (judge IN - OUT against the run's largest TOTAL IN); unconverged(lst) -> count of
      "FAILED TO MEET SOLVER CONVERGENCE CRITERIA" (the API run still ends with Normal termination: P8)
"""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
NORMAL = "Normal termination of simulation"
LOG = "api_log.json"
XFILE = "api_final_x.npy"

__all__ = ["find_libmf6", "open_api", "address", "live", "x_index", "nodelist0", "set_k", "solve_step", "ApiLog",
           "write_back_ts", "replay", "lst_discrepancy", "lst_rate_balance", "unconverged", "LOG", "XFILE", "NORMAL"]


# ------------------------------------------------------------------------------ library and addresses
def find_libmf6(lib=None, exe=None) -> str:
    """libmf6.so: the given path, else next to the mf6 executable (also one/two folders below), else <repo>/.bin."""
    if lib:
        if not Path(lib).is_file():
            raise FileNotFoundError(f"libmf6 not found: {lib}")
        return str(Path(lib).resolve())
    roots = [Path(exe).resolve().parent] if exe else []
    roots.append(REPO / ".bin")
    for here in roots:
        for p in [here / "libmf6.so", *sorted(here.glob("*/libmf6.so")), *sorted(here.glob("*/*/libmf6.so"))]:
            if p.is_file():
                return str(p)
    raise FileNotFoundError("libmf6.so not found: pass --lib /path/to/libmf6.so")


def open_api(lib, ws):
    """ModflowApi on ws (absolute), initialized. PITFALL (P12): initialize() in a folder without mfsim.nam (or
    with any input error) makes MF6 STOP the whole Python process (exit code 2, no exception): check first."""
    from modflowapi import ModflowApi
    ws = Path(ws).resolve()
    if not (ws / "mfsim.nam").is_file():
        raise FileNotFoundError(f"{ws}/mfsim.nam not found: the API must run in the simulation folder")
    api = ModflowApi(str(lib), working_directory=str(ws))
    api.initialize()
    return api


def address(api, var, model, pkg="") -> str:
    """'MODEL/PKG/VAR' (upper case, as MF6 stores it) after checking that it exists (P14)."""
    a = api.get_var_address(var.upper(), model.upper(), pkg.upper()) if pkg else api.get_var_address(var.upper(), model.upper())
    names = api.get_input_var_names()
    if a not in names:
        pre = a.rsplit("/", 1)[0] + "/"
        have = sorted(n.rsplit("/", 1)[1] for n in names if n.startswith(pre))
        raise KeyError(f"{a} is not an MF6 variable; {pre} has: {', '.join(have) or 'nothing (wrong model/package name?)'}")
    return a


def live(api, var, model, pkg=""):
    """A live view (get_value_ptr): writes go straight into MF6 memory. get_value returns a COPY (P2)."""
    return api.get_value_ptr(address(api, var, model, pkg))


def x_index(api, model, cellid, shape) -> int:
    """0-based index into MODEL/X of a 0-based (layer, row, col) cell (DIS) or (layer, icell2d) (DISV).
    X holds REDUCED nodes: with IDOMAIN <= 0 cells, row*ncol + col is another cell (P4)."""
    user = int(np.ravel_multi_index(tuple(int(i) for i in cellid), shape))
    dis = next((n.split("/")[1] for n in api.get_input_var_names()
                if n.startswith(model.upper() + "/") and n.endswith("/NODEREDUCED")), None)
    if dis is None:
        return user
    red = api.get_value(f"{model.upper()}/{dis}/NODEREDUCED")
    if red.size != int(np.prod(shape)):                      # no inactive cells: MF6 keeps a size-1 dummy
        return user
    if red[user] <= 0:
        raise ValueError(f"cell {cellid} is inactive (IDOMAIN <= 0): it has no head in X")
    return int(red[user]) - 1


def nodelist0(api, model, pkg):
    """NODELIST of a list package as 0-based indices into X. MF6 stores them 1-BASED (P4)."""
    nb = int(api.get_value(address(api, "NBOUND", model, pkg))[0])
    return api.get_value(address(api, "NODELIST", model, pkg))[:nb] - 1


def set_k(api, model, k11=None, k22=None, k33=None, nodes=None):
    """Change NPF hydraulic conductivity during a run (call after prepare_time_step). Writing K11 alone has NO
    effect: MF6 computed the conductances at initialize. Flag the changed nodes in NODEKCHANGE and set
    KCHANGEPER / KCHANGESTP to the current period / step, as TVK does (P16). nodes: 0-based reduced nodes."""
    sel = slice(None) if nodes is None else np.asarray(nodes, int)
    for name, val in (("K11", k11), ("K22", k22), ("K33", k33)):
        if val is not None:
            live(api, name, model, "NPF")[sel] = val
    live(api, "NODEKCHANGE", model, "NPF")[sel] = 1
    live(api, "KCHANGEPER", model, "NPF")[0] = api.get_value("TDIS/KPER")[0]
    live(api, "KCHANGESTP", model, "NPF")[0] = api.get_value("TDIS/KSTP")[0]


# ------------------------------------------------------------------------------ custom convergence
def solve_step(api, sid, maxiter, on_converged=None):
    """Outer iterations of solution sid (after prepare_solve, before finalize_solve). MF6 does not enforce
    the IMS outer_maximum here: an unconverged step still ends with Normal termination (P8), so the caller
    must look at the returned flag. on_converged() is called after each converged solve; returning False
    (a stress was changed) continues iterating, so heads and stresses are consistent when the step ends (P9)."""
    evals = 0
    for k in range(1, maxiter + 1):
        if api.solve(sid):
            evals += 1
            if on_converged is None or on_converged():
                return True, k, evals
    return False, maxiter, evals


# ------------------------------------------------------------------------------ log
def _js(x):
    if isinstance(x, dict):
        return {str(k): _js(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_js(v) for v in x]
    if isinstance(x, np.ndarray):
        return _js(x.tolist())
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


class ApiLog:
    """WS/api_log.json: what the API run did, step by step (P5: the input files do not show it)."""

    def __init__(self, ws, mode, **meta):
        self.ws = Path(ws)
        self.data = {"tool": "api-builder", "mode": mode, "meta": _js(meta), "steps": [], "series": {},
                     "finalized": False, "final_x": None, "writeback": {}, "compare": {}}

    def series(self, pkg, address_, field, cellids, term=None):
        """Declare an API-set stress of package pkg (budget record `term`, e.g. "WEL", "RCH"); every .step() then
        carries budget={pkg: the m3/d this step must show in the budget file} (check_api compares)."""
        self.data["series"][pkg] = {"address": address_, "field": field, "cellids": _js(cellids),
                                    "term": term or pkg.split("-")[0].split("_")[0].upper()}

    def step(self, **values):
        self.data["steps"].append(_js(values))

    def set(self, key, value):
        self.data[key] = _js(value)

    def final(self, api, model="GWF"):
        """Save MODEL/X from memory (call BEFORE finalize: after it the memory is gone)."""
        np.save(self.ws / XFILE, api.get_value(f"{model.upper()}/X"))
        self.data["final_x"] = XFILE

    def save(self, **kw):
        self.data.update(_js(kw))
        (self.ws / LOG).write_text(json.dumps(self.data, indent=1))
        return self.ws / LOG


# ------------------------------------------------------------------------------ files that re-run the API result
def write_back_ts(sim, model, pname, cellids, times, values, ws=None, tsname=None, exact=True):
    """Rewrite list package `pname` (WEL, RCH, GHB q/recharge/... first value column) of `model` so that every
    cell takes its value from ONE stepwise time series holding the applied values: values[i] applies over
    the step that starts at times[i] (times = step START times, plus the end time). A stepwise TS value is
    used from its time to the next one, so the plain mf6 run reproduces the API run exactly (P5).
    exact=True rewrites the TS file with 17 significant digits: flopy writes 8 DECIMALS (0.002149125 ->
    0.00214912, a recharge off by 2e-6 relative)."""
    import flopy
    m = sim.get_model(model)
    old = m.get_package(pname)
    cls = type(old)
    tsname = tsname or f"{pname.lower().replace('-', '_')}_api"
    fname = f"{model}.{pname.lower()}_api.ts"
    times = [float(t) for t in times]
    vals = [float(v) for v in values] + [float(values[-1])]
    if len(times) != len(vals):
        raise ValueError("times must be the step start times plus the end time (len(values) + 1)")
    kw = dict(pname=pname, save_flows=True)
    m.remove_package(pname)
    new = cls(m, stress_period_data={0: [[tuple(c), tsname] for c in cellids]}, maxbound=len(cellids), **kw)
    new.ts.initialize(filename=fname, timeseries=list(zip(times, vals)), time_series_namerecord=tsname,
                      interpolation_methodrecord="stepwise")
    new.write()
    new.ts.write() if hasattr(new.ts, "write") else None
    m.name_file.write()
    if exact:
        rows = "\n".join(f"  {t:.17g}  {v:.17g}" for t, v in zip(times, vals))
        (Path(sim.sim_path) / fname).write_text(
            f"BEGIN attributes\n  NAMES  {tsname}\n  METHODS  stepwise\nEND attributes\n\n"
            f"BEGIN timeseries\n{rows}\nEND timeseries\n")
    return fname


def replay(ws, exe, tmp=None) -> dict:
    """Run the plain mf6 executable on a copy of the INPUT files of ws and compare every head record."""
    import flopy
    ws = Path(ws)
    own = tmp is None
    tmp = Path(tmp or tempfile.mkdtemp(prefix="api_replay_"))
    try:
        if tmp.exists():
            shutil.rmtree(tmp)
        skip = {".hds", ".cbc", ".lst", ".npy", ".json", ".ucn", ".bud", ".csv"}
        shutil.copytree(ws, tmp, ignore=lambda d, fs: [f for f in fs if Path(f).suffix.lower() in skip])
        p = subprocess.run([str(exe)], cwd=tmp, capture_output=True, text=True)
        normal = NORMAL in (tmp / "mfsim.lst").read_text(errors="replace") if (tmp / "mfsim.lst").exists() else False
        out = {"normal": normal, "rc": p.returncode}
        hds = sorted(ws.glob("*.hds"))
        if not normal or not hds:
            return {**out, "max_dh": float("inf"), "nrec": 0}
        a = flopy.utils.HeadFile(str(hds[0]))
        b = flopy.utils.HeadFile(str(tmp / hds[0].name))
        ta, tb = a.get_times(), b.get_times()
        if len(ta) != len(tb) or not np.allclose(ta, tb):
            return {**out, "max_dh": float("inf"), "nrec": len(tb), "times_differ": True}
        da, db = a.get_alldata(), b.get_alldata()
        return {**out, "max_dh": float(np.abs(da - db).max()), "nrec": len(ta)}
    finally:
        if own:
            shutil.rmtree(tmp, ignore_errors=True)


def lst_discrepancy(lst) -> list:
    t = Path(lst).read_text(errors="replace") if Path(lst).exists() else ""
    return [float(v) for v in re.findall(r"PERCENT DISCREPANCY =\s+([-+\d.Ee]+)", t)]


def lst_rate_balance(lst) -> list:
    """(TOTAL IN rate, IN - OUT rate) of every volume budget table of a model .lst (rates column). Judge
    IN - OUT against the run's largest TOTAL IN: the PERCENT DISCREPANCY of a step with almost no flow
    (well off, steady) is a ratio of round-off (25 % at 0.23 m3/d with IN - OUT = -6e-8 m3/d)."""
    t = Path(lst).read_text(errors="replace") if Path(lst).exists() else ""
    num = r"([-+]?[\d.]+(?:[Ee][-+]?\d+)?)"
    tin = re.findall(rf"TOTAL IN =\s+{num}\s+TOTAL IN =\s+{num}", t)
    dif = re.findall(rf"IN - OUT =\s+{num}\s+IN - OUT =\s+{num}", t)
    return [(float(a[1]), float(b[1])) for a, b in zip(tin, dif)]


def unconverged(lst) -> int:
    t = Path(lst).read_text(errors="replace") if Path(lst).exists() else ""
    return t.count("FAILED TO MEET SOLVER CONVERGENCE CRITERIA")


# ================================================================================================ --test
# Reproduces the pitfall numbers of details.md that are not template modes. Each case runs in a child
# process: MF6 can end or crash the process (P12, P13).
def _base(ws, exe, q=(-800.0, -1500.0, -1500.0, -500.0), idomain=None):
    import flopy
    ws = Path(ws)
    if ws.exists():
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, nper=4, perioddata=[(10.0, 10, 1.0)] * 4, time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-8, inner_dvclose=1e-10, rcloserecord=1e-6)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=31, ncol=31, delr=50.0, delc=50.0, top=0.0, botm=-20.0,
                            idomain=1 if idomain is None else idomain)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfsto(gwf, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, r, c), 10.0] for r in range(31) for c in (0, 30)])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={k: [[(0, 15, 15), q[k]]] for k in range(4)}, pname="WEL-1")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    return sim


CTRL = (0, 15, 18)


def _loop(lib, ws, hook=None, where="post_pts", finalize=True, maxiter=100):
    """Low-level loop; hook(api, istep) at 'pre_pts' (before prepare_time_step), 'post_pts' (after it),
    'post_solve' (after the step converged, before finalize_solve). Returns rows (t, h_ctrl, q_wel)."""
    api = open_api(lib, ws)
    x = live(api, "X", "GWF")
    sv = live(api, "SIMVALS", "GWF", "WEL-1")
    ic = x_index(api, "GWF", CTRL, (1, 31, 31))
    rows, i = [], 0
    while api.get_current_time() < api.get_end_time():
        if hook and where == "pre_pts":
            hook(api, i)
        api.prepare_time_step(api.get_time_step())
        if hook and where == "post_pts":
            hook(api, i)
        api.prepare_solve(1)
        ok, _, _ = solve_step(api, 1, maxiter)
        if hook and where == "post_solve":
            hook(api, i)
        api.finalize_solve(1)
        api.finalize_time_step()
        rows.append((api.get_current_time(), float(x[ic]), float(sv[0])))
        i += 1
    if finalize:
        api.finalize()
    return np.array(rows), api


def _case(name, lib, exe, work):
    """One --test case; prints 'name key=value ...' and returns a dict."""
    import flopy
    ws = Path(work) / name
    r = {}
    if name == "address":                                    # P14
        _base(ws, exe)
        api = open_api(lib, ws)
        names = set(api.get_input_var_names())
        r["n_vars"] = len(names)
        for a in ("gwf/wel-1/q", "GWF/WEL-1/Q", "GWF/WEL_0/Q", "GWF/HEAD", "GWF/WEL-1/RATE"):
            try:
                api.get_value_ptr(a)
                r[a] = "ok"
            except Exception as e:                          # noqa: BLE001
                r[a] = "error: " + str(e).split("'")[-2][:60]
        r["chd_pname"] = next(n.split("/")[1] for n in names if n.startswith("GWF/CHD"))
        r["q_before_first_step"] = float(api.get_value("GWF/WEL-1/Q")[0])
        api.finalize()
    elif name == "bound_vs_q":                               # P1: BOUND is not read by WEL in 6.8.1
        for var in ("BOUND", "Q"):
            _base(ws, exe)
            rows, _ = _loop(lib, ws, lambda a, i, v=var: a.get_value_ptr(f"GWF/WEL-1/{v}").__setitem__(..., -3000.0))
            r[f"{var}: q_applied"] = rows[0, 2]
            r[f"{var}: h_ctrl(t=1)"] = round(rows[0, 1], 4)
    elif name == "copy_vs_view":                             # P2
        for how in ("get_value", "get_value_ptr", "set_value"):
            _base(ws, exe)
            def hk(a, i, how=how):
                if how == "set_value":
                    a.set_value("GWF/WEL-1/Q", np.array([-3000.0]))
                else:
                    getattr(a, how)("GWF/WEL-1/Q")[...] = -3000.0
            rows, _ = _loop(lib, ws, hk)
            r[f"{how}: q_applied"] = rows[0, 2]
    elif name == "timing":                                   # P3
        _base(ws, exe)
        rows0, _ = _loop(lib, ws)
        r["none: h_ctrl(t=1), (t=11)"] = (round(rows0[0, 1], 4), round(rows0[10, 1], 4))
        for where in ("pre_pts", "post_pts", "post_solve"):
            _base(ws, exe)
            rows, _ = _loop(lib, ws, lambda a, i: a.get_value_ptr("GWF/WEL-1/Q").__setitem__(..., -3000.0), where)
            disc = lst_discrepancy(ws / "gwf.lst")
            r[f"{where}: q(t=1,10,11,20)"] = tuple(float(v) for v in rows[[0, 9, 10, 19], 2])
            r[f"{where}: h_ctrl(t=1), (t=11)"] = (round(rows[0, 1], 4), round(rows[10, 1], 4))
            r[f"{where}: max |budget discrepancy| %"] = round(max(abs(d) for d in disc), 2)
    elif name == "nodes":                                    # P4
        _base(ws, exe)
        api = open_api(lib, ws)
        while api.get_current_time() < api.get_end_time():
            api.update()
        x = api.get_value("GWF/X")
        nl = api.get_value("GWF/WEL-1/NODELIST")
        r["NODELIST"] = int(nl[0])
        r["well cell head x[NODELIST-1]"] = round(float(x[nl[0] - 1]), 4)
        r["x[NODELIST] (neighbour)"] = round(float(x[nl[0]]), 4)
        api.finalize()
        idm = np.ones((1, 31, 31), int)
        idm[0, 0:5, 5] = 0
        idm[0, 25:31, 5] = 0
        ws2 = Path(work) / "nodes_idomain"
        _base(ws2, exe, idomain=idm)
        api = open_api(lib, ws2)
        while api.get_current_time() < api.get_end_time():
            api.update()
        x = api.get_value("GWF/X")
        ic = x_index(api, "GWF", CTRL, (1, 31, 31))
        api.finalize()
        h = flopy.utils.HeadFile(str(ws2 / "gwf.hds")).get_data()
        r["idomain: len(X)"] = int(x.size)
        r["idomain: true h_ctrl"] = round(float(h[CTRL]), 4)
        r["idomain: x[row*ncol+col]"] = round(float(x[15 * 31 + 18]), 4)
        r["idomain: x[x_index]"] = round(float(x[ic]), 4)
    elif name == "time":                                     # P7
        _base(ws, exe)
        api = open_api(lib, ws)
        r["before first step: t, dt"] = (api.get_current_time(), api.get_time_step())
        api.prepare_time_step(5.0)
        r["after prepare_time_step(5.0): t, dt"] = (api.get_current_time(), api.get_time_step())
        r["TDIS/KPER, KSTP (1-based)"] = (int(api.get_value("TDIS/KPER")[0]), int(api.get_value("TDIS/KSTP")[0]))
        api.prepare_solve(1)
        solve_step(api, 1, 100)
        api.finalize_solve(1)
        api.finalize_time_step()
        for fn in ("get_time_units", "get_var_units"):
            try:
                getattr(api, fn)("GWF/X") if fn == "get_var_units" else getattr(api, fn)()
                r[fn] = "ok"
            except NotImplementedError:
                r[fn] = "NotImplementedError"
        r["TDIS/ITMUNI"] = int(api.get_value("TDIS/ITMUNI")[0])
        api.finalize()
        # DELT changed through the pointer: heads use it, the clock does not
        _base(ws, exe)
        rows0, _ = _loop(lib, ws)
        _base(ws, exe)
        rows, _ = _loop(lib, ws, lambda a, i: a.get_value_ptr("TDIS/DELT").__setitem__(..., 3.0) if i == 1 else None)
        r["DELT=3 at step 2: t, h_ctrl vs untouched"] = (rows[1, 0], round(rows[1, 1], 4), round(rows0[1, 1], 4))
        r["DELT=3: end time"] = rows[-1, 0]
    elif name == "ats":                                      # P7: the API loop follows ATS
        sim = _base(ws, exe)
        tdis = sim.get_package("tdis")
        tdis.perioddata.set_data([(10.0, 1, 1.0)] * 4)
        tdis.ats.initialize(maxats=4, perioddata=[(k, 0.1, 0.01, 5.0, 2.0, 5.0) for k in range(4)])
        sim.write_simulation(silent=True)
        ref = Path(work) / "ats_ref"
        if ref.exists():
            shutil.rmtree(ref)
        shutil.copytree(ws, ref)
        subprocess.run([exe], cwd=ref, capture_output=True)
        api = open_api(lib, ws)
        dts = []
        while api.get_current_time() < api.get_end_time():
            api.prepare_time_step(0.0)
            dts.append(api.get_time_step())
            api.prepare_solve(1)
            solve_step(api, 1, 100)
            api.finalize_solve(1)
            api.finalize_time_step()
        api.finalize()
        a = flopy.utils.HeadFile(str(ws / "gwf.hds")).get_alldata()
        b = flopy.utils.HeadFile(str(ref / "gwf.hds")).get_alldata()
        r["ATS steps"] = len(dts)
        r["first dt"] = tuple(dts[:4])
        r["max |h_api - h_mf6|"] = float(np.abs(a - b).max())
    elif name == "unconverged":                              # P8
        _base(ws, exe)
        rows, _ = _loop(lib, ws, maxiter=1)
        r["unconverged steps in gwf.lst"] = unconverged(ws / "gwf.lst")
        r["mfsim.lst Normal termination"] = NORMAL in (ws / "mfsim.lst").read_text()
    elif name == "no_finalize":                              # P6
        _base(ws, exe)
        rows, api = _loop(lib, ws, finalize=False)
        r["mfsim.lst Normal termination"] = NORMAL in (ws / "mfsim.lst").read_text()
        r["head records"] = len(flopy.utils.HeadFile(str(ws / "gwf.hds")).get_times())
        r["gwf.lst budgets"] = len(lst_discrepancy(ws / "gwf.lst"))
    elif name == "k_change":                                 # P16: K arrays need the TVK change flags
        _base(ws, exe)
        r["K unchanged: h_ctrl(1 d), (40 d)"] = tuple(round(v, 4) for v in _loop(lib, ws)[0][[0, -1], 1])
        _base(ws, exe)
        rows, _ = _loop(lib, ws, lambda a, i: a.get_value_ptr("GWF/NPF/K11").__setitem__(..., 20.0) if i == 0 else None)
        r["K11 = 20 written only"] = tuple(round(v, 4) for v in rows[[0, -1], 1])
        _base(ws, exe)
        rows, _ = _loop(lib, ws, lambda a, i: set_k(a, "GWF", 20.0, 20.0, 20.0) if i == 0 else None)
        r["set_k(20) with NODEKCHANGE"] = tuple(round(v, 4) for v in rows[[0, -1], 1])
        sim = _base(Path(work) / "k_change_file", exe)
        sim.get_model("gwf").npf.k.set_data(20.0)
        sim.write_simulation(silent=True)
        subprocess.run([exe], cwd=Path(work) / "k_change_file", capture_output=True)
        h = flopy.utils.HeadFile(str(Path(work) / "k_change_file" / "gwf.hds")).get_alldata()[:, 0, 15, 18]
        r["K = 20 in the input file (mf6)"] = (round(float(h[0]), 4), round(float(h[-1]), 4))
    elif name == "sequential":                               # P13: finalize, then a new simulation: fine
        _base(ws, exe)
        a, _ = _loop(lib, ws)
        ws2 = Path(work) / "sequential_2"
        _base(ws2, exe, q=(-100.0,) * 4)
        b, _ = _loop(lib, ws2)
        r["run 1 h_ctrl(end)"] = round(a[-1, 1], 6)
        r["run 2 (q=-100) h_ctrl(end)"] = round(b[-1, 1], 6)
    elif name == "two_open_same_lib":                        # P13: crashes (child process)
        _base(ws, exe)
        ws2 = Path(work) / "two_2"
        _base(ws2, exe, q=(-100.0,) * 4)
        a = open_api(lib, ws)                                  # keep the reference: a dropped ModflowApi
        print("first open", flush=True)                       # object finalizes itself (__del__)
        b = open_api(lib, ws2)
        r["second open"] = f"ok {a is not b}"
    elif name == "two_lib_copies":                           # P13: one library file per simulation works
        _base(ws, exe)
        ws2 = Path(work) / "copies_2"
        _base(ws2, exe, q=(-100.0,) * 4)
        lib2 = Path(work) / "libmf6_copy2.so"
        shutil.copy(lib, lib2)
        a, b = open_api(lib, ws), open_api(lib2, ws2)
        while a.get_current_time() < a.get_end_time():
            a.update()
            b.update()
        r["h_ctrl sim1, sim2"] = (round(float(a.get_value("GWF/X")[15 * 31 + 18]), 6),
                                   round(float(b.get_value("GWF/X")[15 * 31 + 18]), 6))
        a.finalize()
        b.finalize()
    elif name == "wrong_cwd":                                # P12 (child process in a folder without mfsim.nam)
        from modflowapi import ModflowApi
        ws.mkdir(parents=True, exist_ok=True)
        os.chdir(ws)
        ModflowApi(lib).initialize()
        r["initialize"] = "returned"
    elif name == "modflowapi":                               # P10, P15
        from modflowapi import Callbacks, run_simulation
        _base(ws, exe)
        seen = {}

        def cb(sim, step):
            if step == Callbacks.initialize:
                seen["spd at initialize"] = repr(sim.get_model("gwf").get_package("wel-1").stress_period_data.values)
            if step == Callbacks.timestep_start and "kper" not in seen and sim.kper == 1:
                seen["kper"] = (sim.kper, sim.kstp, int(sim.mf6.get_value("TDIS/KPER")[0]))
                try:
                    sim.totim
                    seen["sim.totim"] = "ok"
                except AttributeError as e:
                    seen["sim.totim"] = f"AttributeError: {e}"
        run_simulation(lib, str(ws), cb)
        r.update(seen)
    print(name + " " + json.dumps(_js(r)), flush=True)
    return r


TESTS = ["address", "bound_vs_q", "copy_vs_view", "timing", "nodes", "time", "ats", "unconverged", "no_finalize", "k_change",
         "sequential", "two_open_same_lib", "two_lib_copies", "wrong_cwd", "modflowapi"]


def _expect(name, r, rc):
    """The tested numbers (MF6 6.8.1): (ok, text)."""
    try:
        if name == "address":
            return (r["GWF/WEL-1/Q"] == "ok" and r["gwf/wel-1/q"].startswith("error") and r["GWF/WEL_0/Q"].startswith("error")
                    and r["chd_pname"] == "CHD_0" and r["q_before_first_step"] == 0.0), "lower case / wrong name -> error"
        if name == "bound_vs_q":
            return r["BOUND: q_applied"] == -800.0 and r["Q: q_applied"] == -3000.0, "BOUND ignored, Q used"
        if name == "copy_vs_view":
            return (r["get_value: q_applied"] == -800.0 and r["get_value_ptr: q_applied"] == -3000.0
                    and r["set_value: q_applied"] == -3000.0), "copy has no effect"
        if name == "timing":
            return (r["pre_pts: q(t=1,10,11,20)"] == (-800.0, -3000.0, -1500.0, -3000.0)
                    and r["post_pts: q(t=1,10,11,20)"] == (-3000.0,) * 4
                    and r["post_solve: h_ctrl(t=1), (t=11)"][0] == r["none: h_ctrl(t=1), (t=11)"][0]
                    and r["post_solve: max |budget discrepancy| %"] > 50), "period start overwrites; post-solve lags"
        if name == "nodes":
            return (r["x[NODELIST] (neighbour)"] != r["well cell head x[NODELIST-1]"]
                    and r["idomain: x[x_index]"] == r["idomain: true h_ctrl"]
                    and r["idomain: x[row*ncol+col]"] != r["idomain: true h_ctrl"]), "1-based, reduced"
        if name == "time":
            return (r["after prepare_time_step(5.0): t, dt"] == (1.0, 1.0) and r["get_time_units"] == "NotImplementedError"
                    and r["DELT=3: end time"] == 40.0), "dt argument ignored; t = end of step"
        if name == "ats":
            return r["ATS steps"] == 28 and r["max |h_api - h_mf6|"] == 0.0, "API loop = mf6 with ATS"
        if name == "unconverged":
            return r["unconverged steps in gwf.lst"] > 0 and r["mfsim.lst Normal termination"], "unconverged + Normal"
        if name == "no_finalize":
            return not r["mfsim.lst Normal termination"], "no Normal termination line"
        if name == "k_change":
            return (r["K11 = 20 written only"] == r["K unchanged: h_ctrl(1 d), (40 d)"]
                    and r["set_k(20) with NODEKCHANGE"] == r["K = 20 in the input file (mf6)"]), "K11 alone ignored"
        if name == "sequential":
            return r["run 2 (q=-100) h_ctrl(end)"] == 9.840128, "second simulation after finalize is right"
        if name == "two_open_same_lib":
            return rc != 0, f"process ended with code {rc}"
        if name == "two_lib_copies":
            return r["h_ctrl sim1, sim2"] == (9.200639, 9.840128), "separate copies are independent"
        if name == "wrong_cwd":
            return rc != 0 and "initialize" not in r, f"process ended with code {rc} (no Python exception)"
        if name == "modflowapi":
            return r["kper"][0] == 1 and r["kper"][2] == 2 and r["sim.totim"].startswith("AttributeError"), "0-based kper"
    except (KeyError, TypeError, IndexError) as e:
        return False, f"missing {e}"
    return False, "unknown"


def _run_tests(lib, exe, work, only=None) -> int:
    bad = 0
    for name in only or TESTS:
        p = subprocess.run([sys.executable, __file__, "--case", name, "--lib", lib, "--exe", exe, "--work", str(work)],
                           capture_output=True, text=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
        line = next((l for l in p.stdout.splitlines() if l.startswith(name + " ")), "")
        r = json.loads(line[len(name) + 1:]) if line else {}
        r = {k: tuple(v) if isinstance(v, list) else v for k, v in r.items()}
        ok, why = _expect(name, r, p.returncode)
        bad += not ok
        print(f"[{'PASS' if ok else 'FAIL'}] {name} (rc={p.returncode}): {why}\n    {json.dumps(r)[:900]}")
        if not ok and not line:
            print("    " + (p.stdout + p.stderr)[-800:].replace("\n", "\n    "))
    print(f"tools_api --test: {len(only or TESTS) - bad} PASS, {bad} FAIL")
    return 1 if bad else 0


def main() -> int:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--test", action="store_true", help="reproduce the pitfall numbers (details.md)")
    ap.add_argument("--case", default=None, help=argparse.SUPPRESS)
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--lib", default=None)
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--work", default=None, help="keep the test workspaces here")
    a = ap.parse_args()
    lib = find_libmf6(a.lib, a.exe)
    exe = str(Path(a.exe).resolve())
    if a.case:
        _case(a.case, lib, exe, Path(a.work))
        return 0
    if a.test:
        work = Path(a.work) if a.work else Path(tempfile.mkdtemp(prefix="api_tools_test_"))
        work.mkdir(parents=True, exist_ok=True)
        try:
            return _run_tests(lib, exe, work.resolve(), a.only)
        finally:
            if not a.work:
                shutil.rmtree(work, ignore_errors=True)
    ap.print_help()
    return 0


if __name__ == "__main__":
    sys.dont_write_bytecode = True
    sys.exit(main())
