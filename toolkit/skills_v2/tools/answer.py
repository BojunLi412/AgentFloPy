"""Read the answer out of a MODFLOW 6 workspace in one call, and write answer.json. Each function finds the
output files from the MF6 input files, prints what it read (file, model, point, time, units, sign) and returns
a float (or a dict of floats). Built on mf6_read.py; tested in test_agent_tools.py (MF6 6.8.1, flopy 3.11).

Coordinates: x from the WEST edge, y from the SOUTH edge (model coordinates). layer is 0-based; z (an
elevation) picks the layer instead. time: model time (days); None = last saved; between two saved records the
value is interpolated linearly in time; t = 0 is the initial condition (IC).
WS: the folder with mfsim.nam (or a folder holding several simulations, e.g. ws/gwf + ws/prt).

Python:
    import sys; sys.path.insert(0, "<repo>/skills_v2/tools"); from answer import *
    h  = head_at(ws, x=750, y=0.5)                          # head (m), last saved time
    c  = conc_at(ws, 250, 150, time=365.0)                  # GWT concentration;  temp_at for GWE
    x, y, hh = field(ws, "head", layer=0)                   # whole layer: x[np.nanargmax(hh)] = divide
    s  = drawdown(ws, 85, 0, t0=0.0, t1=10.0)               # h(t0) - h(t1), + = head fell; t0=0: initial head
    hw = well_head(ws, well=1)                              # MAW well-bore head (not the cell head)
    t  = time_to(ws, 100, 0, 0.5, what="conc")              # first time C(x, y) rises to 0.5
    cp = pumped(ws, ["WEL-1", "WEL-2"], time=365.0)         # flow-weighted C (or T) of the water they extract
    tp = time_to_pumped(ws, 0.005, ["WEL-1"], direction="down")  # first time it falls to 0.005
    q  = budget(ws, "CHD", package="CHD-2")                 # m3/d, + = into the aquifer; t0, t1: volume
    f  = capture(ws, package="WEL-1")                       # fraction of PRT particles ending in WEL-1 cells
    tt = travel_times(ws, package="DRN-1", unit="yr")       # dict n, min, median, mean, max, ...
    write_answer(ws, {"h_x750_m": h, "q_m3_per_d": q})      # checks every value is a finite number
Command line:
    python answer.py head WS X Y [--layer K | --z Z] [--time T]      (also: conc, temp)
    python answer.py drawdown WS X Y --t0 T0 --t1 T1 [--layer K]
    python answer.py well-head WS [--well 1] [--time T]
    python answer.py time-to WS X Y VALUE [--what conc|head|temp] [--direction up|down]
    python answer.py pumped WS PKG [PKG ...] [--time T]
    python answer.py time-to-pumped WS VALUE PKG [PKG ...] [--direction down|up]
    python answer.py budget WS TERM [--package P] [--model M] [--t0 T0] [--t1 T1]
    python answer.py capture WS (--package P | --zone Z | --box XMIN XMAX YMIN YMAX)
    python answer.py travel WS [--package P | --zone Z | --box ...] [--unit d|yr]
    python answer.py write WS key=value [key=value ...]

Provenance (WS/answer_provenance.json; written automatically, checked by provenance.py):
    Every number these functions return is a float that remembers where it was read (a Reading: .expr, .refs),
    and each call is logged in <its ws>/answer_provenance.json ("readings", the last 400): the function and its
    arguments, the output file and variable, the cell (1-based layer, row, column; layer_index = the 0-based
    layer= argument), the cell centre x, y, z and the point asked for, the simulated time read (saved record,
    linear in time between two records, or the initial condition), the interpolation, the model unit and, for
    pumped(), the flow-weighted mean. Arithmetic on a Reading keeps both (a unit conversion v * 1000 / 86400, a
    mean of two layers 0.5 * (a + b), round(v, 3)); float(v), numpy and math functions drop them.
    write_answer(ws, values) stores for each key the reading(s) the value came from and the arithmetic done on
    them under "keys": it follows a Reading, otherwise it matches the plain number against the readings logged
    (exactly; rounded to its printed digits; times the factor from the reading's unit to the unit in the key's
    name, e.g. m3/d -> L/s for ..._L_per_s; the difference, sum or mean of two readings). It prints one
    "[provenance]" line per key. Values that answer.py did not read (flopy, mf6_read, your own code) need an
    entry by hand FIRST: note_provenance(ws, key, reads, ...) (or computed="<how>" for a searched or fitted value),
    then write_answer. v2.7: write_answer refuses (UntracedAnswer, nothing written) a value that neither a reading
    nor such an entry gives, and writes a placement.json template of the request's features when there is none.
  File: {"format": "answer_provenance/1", "keys": {KEY: ENTRY, ...}, "readings": [READING, ...]}
  ENTRY   {"value": 30.91, "expr": "0.5 * (r1 + r2)", "readings": {"r1": READING, "r2": READING},
           "unit": "C", "note": "linear between the cell centres at z = -14.5 and -15.5 m"}
           expr: arithmetic on the reading ids (+ - * / **, round, abs, min, max; one reading: may be left out).
           Instead of expr: "combine": "mean" | "sum" | "difference" (r1 - r2, in the order given) or "weights":
           [w1, w2, ...], then "factor" and "offset": value = factor * combined + offset (defaults 1 and 0).
           Or "computed": "<how>" for an answer the arithmetic cannot express (a peak refined by a parabola, a fit,
           a search result): the readings are re-checked, the computation is not (provenance.py asks for one line).
  READING as answer.py writes it: {"id", "fn": "temp_at", "args": {"x": 45.0, "y": 45.0, "z": -15.0, ...},
           "ws", "value", "file", "variable", "model", "layer" (1-based), "layer_index" (0-based), "row", "col",
           "node", "centre": [x, y, z], "cell_top", "cell_bot", "point", "time", "time_how", "time_records",
           "unit", "interpolation", "made" (when), "estimate_seen" (each estimate.json found then in the reading's
           folder, its file's folder or up to 3 folders above: [{"path" (relative to "ws"), "hash" of its
           estimates}]; finish_gate.py reports whether WS/estimate.json was written before the first answer reading
           and changed since: information only), ...}: provenance.py re-reads it by calling fn(ws, **args) again.
  READING by hand, one value read from the output: {"file": "gwe.ucn" (relative to WS), "variable":
           "TEMPERATURE" (HEAD, CONCENTRATION, STAGE, ...; a budget text such as CHD or WEL; or a column of an OBS
           csv), "cell": [16, 23, 23] (1-based layer, row, column as in the MF6 input files; DISV [layer, cell2d];
           or "node": n, 1-based), "time": 180.0 (simulated time in model units; left out = last saved),
           "package": "CHD-2" and "part": "net" | "in" | "out" (budget: the sum over the package's entries, or
           over "cell"/"cells" if given; + = into the model), "value": the number you read}
           A budget record with named fields: "part" names the field read, its value in the cell (the mean over
           "cells"): DATA-SPDIS (specific discharge) "part": "qx" | "qy" | "qz"; DATA-SAT "sat"; an auxiliary
           variable of a package ("CONCENTRATION"). Without "part" a DATA-SPDIS reading passes when any component
           gives the answer. A reading the check cannot do or interpret (file gone, no such record, field or
           time; FLOW-JA-FACE by cell, one flow per cell connection, whose re-read differs) is a WARN
           "provenance:reread:<key>" to fix or answer, never a FAIL.
  Python:
    note_provenance(ws, "ground_temp_C", [dict(file="gwe.ucn", variable="TEMPERATURE", cell=[15, 23, 23], time=180.0), dict(file="gwe.ucn", variable="TEMPERATURE", cell=[16, 23, 23], time=180.0)], combine="mean", unit="C")
"""
from __future__ import annotations

import argparse
import atexit
import functools
import inspect
import json
import math
import os
import re
import sys
import time as _time
import uuid
import warnings
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import mf6_read as R  # noqa: E402
import mf6_units as U  # noqa: E402
import units as _UN  # noqa: E402

__all__ = ["head_at", "conc_at", "temp_at", "field", "drawdown", "well_head", "time_to", "pumped", "pumped_series", "time_to_pumped",
           "budget", "capture", "travel_times", "write_answer", "find_sim", "note_provenance"]

_TXT = {"head": ("GWF6", "HEAD"), "conc": ("GWT6", "CONCENTRATION"), "temp": ("GWE6", "TEMPERATURE")}


def _say(msg):
    print(msg, flush=True)


# ============================================================================ provenance: what each value is
PROV_FILE = "answer_provenance.json"
PROV_FORMAT = "answer_provenance/1"
MAX_LOG = 400                   # readings kept in a folder's log
MAX_SERIES = 5000               # values of a series kept in its reading (for matching a peak or an element)
EST_FILE = "estimate.json"      # the solver's independent estimates (estimate_check.py)
EST_LEVELS = 3                  # folders above a reading's folder searched for EST_FILE (as finish_gate.py)
_STACK: list = []               # details of the reader calls in progress (a reader called by another one)
_PENDING: dict = {}             # folder -> readings not yet written to its answer_provenance.json
_ALL: list = []                 # every reading of this process (newest last)
_OFF = [os.environ.get("AGENT_FLOPY_PROVENANCE", "1").strip() == "0"]


def _ex(x):
    return x.expr if isinstance(x, Reading) and x.expr else repr(float(x))


def _refs(*xs):
    out = {}
    for x in xs:
        out.update(getattr(x, "refs", None) or {})
    return out


def _binop(sym, fn, rev=False):
    def op(self, other):
        if isinstance(other, (bool, np.bool_)) or not isinstance(other, (int, float, np.integer, np.floating)):
            return NotImplemented
        a, b = (other, self) if rev else (self, other)
        v = fn(float(a), float(b))
        if not isinstance(v, float):
            return v
        return Reading(v, f"({_ex(a)} {sym} {_ex(b)})", _refs(self, other))
    return op


class Reading(float):
    """A float returned by answer.py that remembers where it was read: .expr (the reading id, or arithmetic on
    reading ids such as "(r1a2b3c4d * 1000.0) / 86400.0") and .refs ({id: reading}). + - * / ** with numbers
    or other Readings, unary minus, abs() and round(v, n) keep them; float(v), numpy and math functions drop
    them (write_answer then matches the plain number against the readings logged)."""

    def __new__(cls, value, expr="", refs=None):
        o = super().__new__(cls, value)
        o.expr, o.refs = expr, dict(refs or {})
        return o

    def __reduce__(self):
        return (Reading, (float(self), self.expr, self.refs))

    __add__ = _binop("+", lambda a, b: a + b)
    __radd__ = _binop("+", lambda a, b: a + b, rev=True)
    __sub__ = _binop("-", lambda a, b: a - b)
    __rsub__ = _binop("-", lambda a, b: a - b, rev=True)
    __mul__ = _binop("*", lambda a, b: a * b)
    __rmul__ = _binop("*", lambda a, b: a * b, rev=True)
    __truediv__ = _binop("/", lambda a, b: a / b)
    __rtruediv__ = _binop("/", lambda a, b: a / b, rev=True)
    __pow__ = _binop("**", lambda a, b: a ** b)
    __rpow__ = _binop("**", lambda a, b: a ** b, rev=True)

    def __neg__(self):
        return Reading(-float(self), f"(-{_ex(self)})", self.refs)

    def __pos__(self):
        return self

    def __abs__(self):
        return Reading(abs(float(self)), f"abs({_ex(self)})", self.refs)

    def __round__(self, ndigits=None):
        if ndigits is None:
            return round(float(self))
        return Reading(round(float(self), ndigits), f"round({_ex(self)}, {int(ndigits)})", self.refs)


def _jsonable(v):
    if isinstance(v, Reading):
        return float(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        v = float(v)
        return v if math.isfinite(v) else None
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (str, int)) or v is None:
        return v
    if isinstance(v, Path):
        return str(v)
    if isinstance(v, dict):
        return {str(k): _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple, set, np.ndarray)):
        return [_jsonable(x) for x in (sorted(v) if isinstance(v, set) else v)]
    return str(v)


def _note(**kw):
    """Add details to the record of the reader call in progress."""
    if _STACK:
        _STACK[-1].update(kw)


def _traced(fn):
    """Log the outermost call of a public reader as a reading and return its value as a Reading."""
    sig = inspect.signature(fn)

    @functools.wraps(fn)
    def wrapper(*a, **k):
        _STACK.append({})
        try:
            out = fn(*a, **k)
        finally:
            det = _STACK.pop()
        if _STACK:                       # called by another reader: goes into the caller's record as a part
            _STACK[-1].setdefault("parts", []).append(dict(fn=fn.__name__, value=_jsonable(out)
                                                           if not isinstance(out, tuple) else None, **det))
            return out
        if _OFF[0]:
            return out
        try:
            return _record(fn.__name__, sig, a, k, det, out)
        except Exception:  # noqa: BLE001   (provenance must never break a reading)
            return out
    return wrapper


def _record(name, sig, a, k, det, out):
    b = sig.bind(*a, **k)
    b.apply_defaults()
    args = dict(b.arguments)
    folder = Path(args.pop("ws")).resolve()
    rid = "r" + uuid.uuid4().hex[:8]
    rec = {"id": rid, "fn": name, "ws": str(folder), "args": _jsonable(args)}
    rec.update(_jsonable(det))
    rec = _paths(rec, lambda p: str(Path(p).resolve()))
    rec["made"] = _time.strftime("%Y-%m-%dT%H:%M:%S")
    try:
        rec["file_mtime"] = os.path.getmtime(rec["file"]) if rec.get("file") else None
    except OSError:
        rec["file_mtime"] = None
    try:
        rec["estimate_seen"] = _estimate_seen(folder, rec.get("file") if isinstance(rec.get("file"), str) else None)
    except Exception:  # noqa: BLE001   (information only)
        pass
    if isinstance(out, dict):                                    # travel_times: one Reading per statistic
        rec["value"] = _jsonable(out)
        _log(folder, rec)
        res = {}
        for s, v in out.items():
            if isinstance(v, float) and not isinstance(v, bool):
                sid = f"{rid}_{s}"
                res[s] = Reading(v, sid, {sid: dict(rec, id=sid, stat=s, value=_jsonable(v))})
            else:
                res[s] = v
        return res
    if isinstance(out, tuple):                                   # field, pumped_series: logged, returned as is
        rec["value"] = None
        if name == "pumped_series" and len(out) == 2 and np.size(out[0]) <= MAX_SERIES:
            rec["series"] = {"times": _jsonable(np.asarray(out[0], float)), "values": _jsonable(np.asarray(out[1], float))}
        _log(folder, rec)
        return out
    rec["value"] = _jsonable(out)
    _log(folder, rec)
    return Reading(float(out), rid, {rid: rec})


def estimates_hash(path) -> str:
    """A short hash of the estimates in an estimate.json ({key: estimate}; the methods and inputs are left out), or
    "unreadable"."""
    import hashlib
    try:
        d = json.loads(Path(path).read_text())
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        return "unreadable"
    if isinstance(d, dict):
        d = {str(k): (v.get("estimate") if isinstance(v, dict) else v) for k, v in d.items()}
    return hashlib.sha1(json.dumps(d, sort_keys=True, default=str).encode()).hexdigest()[:16]


def _estimate_seen(folder, file=None) -> list:
    """Each estimate.json present now in folder, the folder of file, or up to EST_LEVELS folders above them:
    [{"path": relative to folder, "hash": estimates_hash}] (finish_gate.py: written before the first reading?)."""
    dirs = []
    for base in [folder] + ([Path(file).parent] if file else []):
        try:
            b = Path(base).resolve()
        except OSError:
            continue
        for d in [b, *list(b.parents)[:EST_LEVELS]]:
            if d not in dirs:
                dirs.append(d)
    out = []
    for d in dirs:
        f = d / EST_FILE
        if f.is_file():
            out.append({"path": os.path.relpath(f, folder), "hash": estimates_hash(f)})
    return out


def _log(folder, rec):
    _ALL.append(rec)
    del _ALL[:-2000]
    pend = _PENDING.setdefault(str(folder), [])
    pend.append(rec)
    if len(pend) >= 50:
        _flush(folder)


_PATH_KEYS = ("ws", "file", "track", "lst")


def _paths(rec, fn):
    """rec with every path field passed through fn (recursively into parts and readings)."""
    out = {}
    for k, v in rec.items():
        if k in _PATH_KEYS and isinstance(v, str) and v:
            out[k] = fn(v)
        elif k == "parts" and isinstance(v, list):
            out[k] = [_paths(p, fn) if isinstance(p, dict) else p for p in v]
        else:
            out[k] = v
    return out


def _portable(rec, folder):
    """Paths relative to folder where they lie inside it (the folder can be copied or moved)."""
    folder = Path(folder).resolve()

    def rel(p):
        try:
            return str(Path(p).resolve().relative_to(folder)) if Path(p).is_absolute() else p
        except ValueError:
            return p
    return _paths(rec, rel)


def _absolute(rec, folder):
    folder = Path(folder)
    return _paths(rec, lambda p: p if Path(p).is_absolute() else str((folder / p).resolve()))


def _read_prov(path):
    try:
        d = json.loads(Path(path).read_text())
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        return {}
    return d if isinstance(d, dict) else {}


def _write_json(path, data):
    tmp = Path(path).with_suffix(Path(path).suffix + f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(data, indent=1, allow_nan=False, default=str))
    os.replace(tmp, path)


def _flush(folder, file=PROV_FILE):
    pend = _PENDING.pop(str(Path(folder).resolve()), [])
    if not pend:
        return
    try:
        p = Path(folder) / file
        d = _read_prov(p)
        log = list(d.get("readings") or []) if isinstance(d.get("readings"), list) else []
        log += [_portable(r, folder) for r in pend]
        d.setdefault("format", PROV_FORMAT)
        d.setdefault("keys", {})
        d["readings"] = log[-MAX_LOG:]
        _write_json(p, d)
    except (OSError, TypeError, ValueError):
        pass


def _flush_all():
    for f in list(_PENDING):
        _flush(f)


atexit.register(_flush_all)


def _logged_readings(folder, depth=2):
    """Readings of this process and of the answer_provenance.json logs at folder and below (newest first)."""
    folder = Path(folder).resolve()
    out, seen = [], set()
    for r in reversed(_ALL):
        if r.get("id") not in seen:
            seen.add(r.get("id"))
            out.append(r)
    files = [folder / PROV_FILE] + sorted(folder.glob(f"*/{PROV_FILE}"))
    if depth >= 2:
        files += sorted(folder.glob(f"*/*/{PROV_FILE}"))
    for f in files:
        log = _read_prov(f).get("readings")
        if not isinstance(log, list):
            continue
        for r in reversed(log):
            if isinstance(r, dict) and r.get("id") not in seen:
                seen.add(r.get("id"))
                out.append(_absolute(r, f.parent))
    return out


# ------------------------------------------------------------------------------ key unit and value matching
def _key_unit(key):
    """The unit at the end of an answer key ("q_m3_per_d" -> "m3/d", "temp_180d_C" -> "C", "frac" -> None)."""
    t = [x for x in str(key).split("_") if x]
    if len(t) >= 2 and t[-2].lower() == "as":
        t = t[:-2]                                          # ..._mg_per_L_as_NO3
    special = {"m3s": "m3/s", "cms": "m3/s", "m3d": "m3/d", "pct": "%", "percent": "%", "degC": "C", "mgN": "mg",
               "mgP": "mg", "kgN": "kg", "ugL": "ug/L", "mgL": "mg/L"}
    for n in range(min(6, len(t) - 1), 0, -1):
        tail = t[-n:]
        if tail[0].lower() == "per" or tail[-1].lower() == "per":
            continue
        if not all(x in special or x.lower() == "per" or re.fullmatch(r"[A-Za-zµ%]+\d?", x) for x in tail):
            continue                                        # 180d, x750, 25yr are labels, not units
        if n > 1 and tail[0].lower() != "deg" and not (n % 2 == 1 and all(
                (x.lower() == "per") == (j % 2 == 1) for j, x in enumerate(tail))):
            continue                                        # several tokens make a unit only as u per u (per u)
        s = "".join("/" if x.lower() == "per" else special.get(x, x) + " " for x in tail).replace(" /", "/").strip()
        try:
            _UN._parse_unit(s)
        except Exception:  # noqa: BLE001
            continue
        if n == 1 and len(s) == 1 and s not in "mdhCKs%":
            continue
        return s
    return None


def _unit_factor(src, dst):
    """Factor from unit src to dst (None if not convertible; temperature differences: C = K)."""
    if not src or not dst:
        return None
    if src == dst:
        return 1.0
    try:
        fs, ds = _UN._parse_unit(src)[:2]
        fd, dd = _UN._parse_unit(dst)[:2]
    except Exception:  # noqa: BLE001
        return None
    if tuple(float(x) for x in ds) != tuple(float(x) for x in dd):
        return None
    return fs / fd


_GENERIC = sorted({1e3, 1e-3, 1e6, 1e-6, 86400.0, 1 / 86400.0, 1e3 / 86400.0, 86.4, 1440.0, 1 / 1440.0, 24.0, 1 / 24.0,
                   60.0, 1 / 60.0, 365.25, 1 / 365.25, 365.0, 1 / 365.0, 1 / 0.3048, 0.3048, 100.0, 0.01,
                   1 / (0.3048 ** 3 * 86400.0), 1 / (3.785411784e-3 * 1440.0), 1 / 3.6e9, 1e-4})


def _digits_tol(v):
    """Half a unit of the last printed digit of v (a value rounded to its printed digits matches)."""
    s = repr(float(v)).lower()
    if "e" in s:
        m, e = s.split("e")
        d = len(m.split(".")[1]) if "." in m else 0
        return 0.5 * 10.0 ** (int(e) - d) * (1 + 1e-9)
    d = len(s.split(".")[1]) if "." in s else 0
    return 0.5 * 10.0 ** (-d) * (1 + 1e-9)


def _rounded(v, r):
    """True when v is r, or r rounded to v's printed digits (and v keeps at least 3 significant digits)."""
    if not (isinstance(r, (int, float)) and math.isfinite(r)):
        return False
    if abs(v - r) <= 1e-12 * max(abs(v), abs(r), 1e-300):
        return True
    tol = _digits_tol(v)
    return abs(v - r) <= tol and tol <= 5e-3 * max(abs(v), 1e-300)


def _decimals(v):
    s = repr(float(v)).lower()
    if "e" in s:
        return None
    return len(s.split(".")[1]) if "." in s else 0


def match_value(v, readings, key=None):
    """(expr, {id: reading}, how) explaining the number v by the readings (newest first), or None: the reading
    itself, rounded to v's digits, times the unit factor reading unit -> key unit (or a common factor), a
    statistic of travel_times, an element of a pumped_series, or the difference / sum / mean of two readings."""
    v = float(v)
    rs = [r for r in readings if isinstance(r, dict)]
    ku = _key_unit(key) if key else None

    def val(r):
        x = r.get("value")
        return float(x) if isinstance(x, (int, float)) and not isinstance(x, bool) else None

    def fmt(expr, r):
        d = _decimals(v)
        exact = val(r) is not None and abs(v - val(r)) <= 1e-12 * max(abs(v), 1e-300)
        return expr if exact or d is None else f"round({expr}, {d})"

    singles = []
    for r in rs:
        if isinstance(r.get("value"), dict):                       # travel_times: one entry per statistic
            for s, x in r["value"].items():
                if isinstance(x, (int, float)) and not isinstance(x, bool):
                    singles.append(dict(r, id=f"{r['id']}_{s}", stat=s, value=float(x)))
        elif isinstance(r.get("series"), dict):                    # pumped_series: elements
            vals = r["series"].get("values") or []
            ts = r["series"].get("times") or []
            for i, x in enumerate(vals):
                if isinstance(x, (int, float)) and math.isfinite(x) and _rounded(v, x):
                    singles.append(dict(r, id=f"{r['id']}_e{i}", element=i, value=float(x),
                                        time=ts[i] if i < len(ts) else None, series=None))
        elif val(r) is not None:
            singles.append(r)
    for r in singles:                                               # 1. the value itself (or rounded)
        if _rounded(v, val(r)):
            return fmt(r["id"], r), {r["id"]: r}, "the value of a reading" + (
                "" if fmt(r["id"], r) == r["id"] else ", rounded")
    for r in singles:                                               # 2. a unit conversion
        x = val(r)
        if not x:
            continue
        f = _unit_factor(r.get("unit"), ku)
        cands = ([f] if f else []) + ([] if f else _GENERIC)
        for c in cands:
            for sgn in (1.0, -1.0):
                y = sgn * c * x
                if (c == f and _rounded(v, y)) or abs(v - y) <= 1e-9 * abs(y):
                    e = f"({r['id']} * {sgn * c!r})"
                    return fmt(e, r) if abs(v - y) > 1e-12 * abs(y) else e, {r["id"]: r}, \
                        f"a reading times {sgn * c:.10g} ({'unit ' + str(r.get('unit')) + ' -> ' + str(ku) if c == f else 'a common unit factor, inferred'})"
        if abs(v + x) <= 1e-12 * abs(x):
            return f"(-{r['id']})", {r["id"]: r}, "a reading with the sign changed"
    pts = [r for r in singles[:60] if r.get("fn") in ("head_at", "conc_at", "temp_at") or r.get("variable")]
    for i, a in enumerate(pts):                                     # 3. two readings combined
        for b in pts[i + 1:]:
            xa, xb = val(a), val(b)
            for expr, y, how in ((f"({a['id']} - {b['id']})", xa - xb, "difference"),
                                 (f"({b['id']} - {a['id']})", xb - xa, "difference"),
                                 (f"0.5 * ({a['id']} + {b['id']})", 0.5 * (xa + xb), "mean"),
                                 (f"({a['id']} + {b['id']})", xa + xb, "sum")):
                if y and abs(v - y) <= 1e-12 * max(abs(y), 1e-300) or (y and _rounded(v, y) and abs(y) > 1e-9):
                    return (expr if abs(v - y) <= 1e-12 * abs(y) else f"round({expr}, {_decimals(v)})"), \
                        {a["id"]: a, b["id"]: b}, f"the {how} of two readings"
    return None


def _brief(r):
    """One line: what a reading is."""
    fn = r.get("fn") or "by hand"
    args = r.get("args") or {}
    pt = ", ".join(f"{k}={_g(args[k])}" for k in ("x", "y", "z", "layer", "time", "t0", "t1", "term", "package",
                                                  "packages", "well", "value") if args.get(k) is not None)
    where = []
    if r.get("file"):
        where.append(f"{Path(r['file']).name} {r.get('variable', '')}".strip())
    cid = r.get("cellid") or r.get("cell")
    if cid:
        where.append(f"cell {tuple(cid)} (1-based)")
    if r.get("layer") and not cid:
        where.append(f"layer {r['layer']} (1-based)")
    if r.get("time") is not None and not isinstance(r.get("time"), list):
        where.append(f"t = {_g(r['time'])}" + (f" ({r['time_how']})" if r.get("time_how") else ""))
    if r.get("stat"):
        where.append(f"statistic {r['stat']}")
    if r.get("element") is not None:
        where.append(f"element {r['element']}")
    return f"{fn}({pt})" + (": " + ", ".join(where) if where else "")


def _key_entry(folder, key, raw, clean, readings):
    if clean is None:
        return {"value": None, "auto": True, "resolved": "null"}
    if isinstance(raw, Reading) and raw.refs:
        e = {"value": clean, "expr": raw.expr, "readings": {i: _portable(r, folder) for i, r in raw.refs.items()},
             "resolved": "returned by answer.py" + ("" if raw.expr in raw.refs else ", with the arithmetic in expr")}
    else:
        m = match_value(clean, readings, key)
        if m is None:
            return {"value": clean, "auto": True, "resolved": None,
                    "note": "no answer.py reading gives this number: read by other code or computed; describe it "
                            "with note_provenance() (format in answer.py)"}
        expr, refs, how = m
        e = {"value": clean, "expr": expr, "readings": {i: _portable(r, folder) for i, r in refs.items()},
             "resolved": f"matched by value: {how}"}
    e["auto"] = True
    ku = _key_unit(key)
    if ku:
        e["key_unit"] = ku
    e["written"] = _time.strftime("%Y-%m-%dT%H:%M:%S")
    return e


def _write_provenance(folder, raw, clean, file):
    folder = Path(folder)
    pf = folder / (PROV_FILE if file == "answer.json" else f"{Path(file).stem}_provenance.json")
    _flush(folder)
    readings = _logged_readings(folder)
    d = _read_prov(pf)
    keys = d.get("keys") if isinstance(d.get("keys"), dict) else {}
    for k, v in raw.items():
        e = _key_entry(folder, k, v, clean[k], readings)
        old = keys.get(k)
        if e.get("resolved") is None and _hand_entry_for(old, clean[k]):
            e = old                                     # keep the entry written by hand for this value
            if e.get("value") is None and clean[k] is not None:
                e["value"] = clean[k]
        keys[k] = e
        if e.get("readings"):
            rs = list(e["readings"].values())
            _say(f"[provenance] {k} = {_g(clean[k])} <- " + (_brief(_absolute(rs[0], folder)) if len(rs) == 1 and
                 e.get("expr") in e["readings"] else f"{e.get('expr')} with " + "; ".join(
                     f"{i}: {_brief(_absolute(r, folder))}" for i, r in e["readings"].items())))
        elif clean[k] is not None:
            _say(f"[provenance] {k} = {_g(clean[k])}: NOT traced to an answer.py reading (describe it with "
                 "note_provenance(); provenance.py checks every key)")
    d["format"] = PROV_FORMAT
    d["keys"] = keys
    d.setdefault("readings", [])
    _write_json(pf, d)
    return pf


def note_provenance(ws, key, reads, expr=None, combine=None, weights=None, factor=1.0, offset=0.0, value=None,
                    unit=None, point=None, time=None, note="", file="answer.json", computed=None):
    """Describe by hand where the answer `key` comes from, when you read the output yourself (flopy, mf6_read,
    an OBS csv). reads: list of dicts, one per value read: file (relative to ws or absolute), variable (HEAD,
    CONCENTRATION, TEMPERATURE, a budget text such as CHD, or an OBS csv column), cell [layer, row, col] 1-based
    (DISV [layer, cell2d]; or node=n), time (simulated, model units; omitted = last saved), budget: package=,
    part="net"|"in"|"out" or a field of the record (DATA-SPDIS: part="qx"|"qy"|"qz"), cells= (several); and
    optionally value (the number you read). The answer =
    factor * combined + offset, combined by expr (on ids r1, r2, ... in the order of reads) or combine "mean",
    "sum", "difference" or weights; or computed="<how>" when the answer is computed from the reads in a way these
    cannot express (a peak refined by a parabola, a fit, a search): the reads are re-checked, the computation is
    not (a WARN to answer in trace.json). point / time: where and when the request asks (for the report). Written
    into WS/answer_provenance.json "keys" (kept when write_answer later writes the same number: call it BEFORE
    write_answer, which refuses a value no reading or entry gives, v2.7). Returns the entry.
        note_provenance(ws, "h_obs_m", [dict(file="gwf.hds", variable="HEAD", cell=[2, 15, 23], time=365.0)], unit="m")"""
    rs = {f"r{i + 1}": _jsonable(dict(r)) for i, r in enumerate(reads)}
    e = {"value": _jsonable(value), "readings": rs, "auto": False, "written": _time.strftime("%Y-%m-%dT%H:%M:%S")}
    try:
        e["estimate_seen"] = _estimate_seen(Path(ws).resolve())        # the reads came before this call
    except Exception:  # noqa: BLE001   (information only)
        pass
    if computed:
        e["computed"] = str(computed)
    elif expr:
        e["expr"] = expr
    elif combine or weights is not None:
        e["combine"] = combine or "weights"
        if weights is not None:
            e["weights"] = _jsonable(weights)
    elif len(rs) == 1:
        e["expr"] = "r1"
    else:
        raise ValueError("several reads: give expr= or combine= / weights=")
    if factor != 1.0:
        e["factor"] = float(factor)
    if offset != 0.0:
        e["offset"] = float(offset)
    for k, v in (("unit", unit), ("point", point), ("time", time), ("note", note)):
        if v:
            e[k] = _jsonable(v)
    pf = Path(ws) / (PROV_FILE if file == "answer.json" else f"{Path(file).stem}_provenance.json")
    d = _read_prov(pf)
    d["format"] = PROV_FORMAT
    d.setdefault("keys", {})
    if not isinstance(d["keys"], dict):
        d["keys"] = {}
    d["keys"][key] = e
    d.setdefault("readings", [])
    _write_json(pf, d)
    _say(f"[provenance] {key}: entry by hand written to {pf}")
    return e


def _g(x):
    return f"{x:.6g}" if isinstance(x, (int, float, np.floating)) else str(x)


# ============================================================================ locating models and files
def _sims(ws):
    ws = Path(ws)
    if (ws / "mfsim.nam").exists():
        return [ws]
    out = sorted(p.parent for p in ws.glob("*/mfsim.nam")) + sorted(p.parent for p in ws.glob("*/*/mfsim.nam"))
    if not out:
        raise FileNotFoundError(f"no mfsim.nam in {ws} or its subfolders")
    return out


def find_sim(ws, mtype, model=None):
    """(simulation folder, model name) of the model of type mtype ('GWF6', 'GWT6', 'GWE6', 'PRT6') below ws."""
    found = []
    for s in _sims(ws):
        for mt, mn, _ in R._models(s):
            if mt == mtype and (model is None or mn.upper() == str(model).upper()):
                found.append((s, mn))
    if not found:
        raise FileNotFoundError(f"no {mtype[:-1]} model" + (f" named {model!r}" if model else "") + f" below {ws}")
    if len(found) > 1:
        raise ValueError(f"{len(found)} {mtype[:-1]} models below {ws}: {[f'{s}:{m}' for s, m in found]}; "
                         "pass model=<name> (or the simulation folder)")
    return found[0]


def _pkgs(sim, mname):
    for mt, mn, pk in R._models(sim):
        if mn.upper() == mname.upper():
            return mt, pk
    raise KeyError(mname)


def _grb(sim, mname):
    mt, pk = _pkgs(sim, mname)
    for ft, fn, pn in pk:
        if ft in ("DIS6", "DISV6", "DISU6"):
            for g in (Path(sim) / f"{fn}.grb", Path(sim) / f"{mname}.{ft[:-1].lower()}.grb"):
                if g.exists():
                    return g
    if mt != "GWF6":                     # MF6 writes .grb files for GWF only: GWT/GWE/PRT use the flow grid
        gw = [mn for t, mn, _ in R._models(sim) if t == "GWF6"]
        if len(gw) == 1:
            return _grb(sim, gw[0])
    raise FileNotFoundError(f"no binary grid file (.grb) for model {mname} in {sim}")


def _units(sim, mname):
    tu = U.time_units(sim)
    lu = U.length_units(sim, mname)
    t = {"DAYS": "d", "SECONDS": "s", "MINUTES": "min", "HOURS": "h", "YEARS": "yr"}.get(tu, "model time units")
    l = {"METERS": "m", "FEET": "ft", "CENTIMETERS": "cm"}.get(lu, "m (length units undefined)")
    return t, l


def _initial(sim, mname, mt):
    """IC strt array of a model (reads the IC input file)."""
    _, pk = _pkgs(sim, mname)
    icf = next((Path(sim) / fn for ft, fn, pn in pk if ft == "IC6"), None)
    if icf is None:
        raise FileNotFoundError(f"model {mname} has no IC package")
    gf = __import__("flopy").mf6.utils.MfGrdFile(str(_grb(sim, mname)), verbose=False)
    shape = (gf.nlay, gf.nrow, gf.ncol) if gf.grid_type.upper() == "DIS" else (
        (gf.nlay, gf.ncpl) if gf.grid_type.upper() == "DISV" else (gf.nodes,))
    for name, _, lines in R.pp_blocks(icf):
        if name == "GRIDDATA":
            arr = R._pp_named_arrays(lines, shape, Path(sim), ["strt"]).get("strt")
            if arr is not None:
                return np.asarray(arr, float)
    raise ValueError(f"could not read STRT from {icf}")


# ============================================================================ values at a point
def _value(ws, what, x, y, layer, z, time, model):
    mtype, text = _TXT[what]
    sim, mname = find_sim(ws, mtype, model)
    path = R._oc_file(sim, mname, text)
    if path is None or not Path(path).exists():
        raise FileNotFoundError(f"model {mname} saves no {text} file: add it to OC (build.oc() does)")
    grb = _grb(sim, mname)
    tu, lu = _units(sim, mname)
    f = R._file(path, text)
    times = np.array(f.get_times(), float)
    kw = dict(layer=layer, z=z)
    if time is None:
        t_used, how = float(times[-1]), "last saved record"
        v = R.value_at(path, grb, x, y, text, time=t_used, **kw)
    else:
        t = float(time)
        j = int(np.argmin(np.abs(times - t)))
        if abs(times[j] - t) <= 1e-6 * max(1.0, abs(t)):
            t_used, how = float(times[j]), "saved record"
            v = R.value_at(path, grb, x, y, text, time=t_used, **kw)
        elif t == 0.0 or t < times[0]:
            if t != 0.0:
                raise ValueError(f"t = {t} is before the first saved time {times[0]:g} (t = 0 is the initial state)")
            a = _initial(sim, mname, mtype)
            if R._grb_type(grb) == "DISU":
                raise NotImplementedError("initial values on DISU: read the IC array yourself")
            k = R._layer_of(grb, x, y, layer, z)
            v, t_used, how = R._at_xy(a, R._grid(grb), k, x, y), 0.0, "initial condition (IC strt)"
        elif t > times[-1]:
            raise ValueError(f"t = {t} is after the last saved time {times[-1]:g}")
        else:
            lo, hi = float(times[times < t].max()), float(times[times > t].min())
            v0 = R.value_at(path, grb, x, y, text, time=lo, **kw)
            v1 = R.value_at(path, grb, x, y, text, time=hi, **kw)
            v = v0 + (v1 - v0) * (t - lo) / (hi - lo)
            t_used, how = t, f"interpolated in time between saved t = {lo:g} and {hi:g}"
    unit = {"head": lu, "conc": "(model concentration unit)", "temp": "C"}[what]
    where = f"layer {layer if layer is not None else 0}" if z is None else f"z = {z:g}"
    ci = _cell_info(grb, x, y, layer, z)                 # v2.7: say which cell was read and its centre elevation
    if ci.get("cellid") and ci.get("centre"):
        where += (f" -> cell {tuple(ci['cellid'])} (1-based; layer index {ci.get('layer_index')}), centre z = "
                  f"{_g(ci['centre'][2])} (top {_g(ci.get('cell_top'))}, bottom {_g(ci.get('cell_bot'))})")
    gt = R._grb_type(grb)
    interp = "bilinear between cell centres" if gt == "DIS" else "linear on the cell-centre triangulation"
    note = "  NOTE: the cell is DRY or inactive (value >= 1e29)" if abs(v) >= R.DRY else ""
    _say(f"[{what}] {_g(v)} {unit} at x = {_g(x)}, y = {_g(y)} (from the south edge), {where}, t = {_g(t_used)} {tu} "
         f"({how}); {Path(path).name} of {mtype[:-1]} model '{mname}', {gt}, {interp}{note}")
    if _STACK:
        recs = [t_used] if "between" not in how else [lo, hi]
        _note(file=str(path) if "initial" not in how else None, variable=text if "initial" not in how else "STRT",
              model=mname, mtype=mtype[:-1], grid=gt, unit=None if what == "conc" else unit, unit_note=unit,
              time_unit=tu, time=t_used, time_requested=time, time_how=how, time_records=recs,
              times_saved=_tsum(times), interpolation=interp, dry=abs(v) >= R.DRY,
              **_cell_info(grb, x, y, layer, z))
    return float(v)


def _tsum(times):
    times = np.asarray(times, float)
    d = {"n": int(times.size), "first": float(times[0]), "last": float(times[-1])} if times.size else {"n": 0}
    if 0 < times.size <= 400:
        d["all"] = [float(t) for t in times]
    return d


def _cell_info(grb, x, y, layer, z):
    """The cell holding (x, y) in the layer chosen (as value_at chooses it): 1-based ids, centre, top, bottom."""
    d = {"point": {"x": _jsonable(x), "y": _jsonable(y), "z": _jsonable(z)},
         "layer_from": "z" if z is not None else ("layer argument (0-based)" if layer is not None
                                                 else "default: layer index 0")}
    try:
        gt = R._grb_type(grb)
        if gt == "DISU":
            return d
        k = R._layer_of(grb, x, y, layer, z)
        mg = R._grid(grb)
        d.update(layer=k + 1, layer_index=k)
        if gt == "DIS":
            r, c = (int(v) for v in mg.intersect(x, y))
            top = float(mg.top[r, c]) if k == 0 else float(mg.botm[k - 1, r, c])
            bot = float(mg.botm[k, r, c])
            d.update(row=r + 1, col=c + 1, cellid=[k + 1, r + 1, c + 1], node=k * mg.nrow * mg.ncol + r * mg.ncol + c + 1,
                     centre=[float(mg.xcellcenters[r, c]), float(mg.ycellcenters[r, c]), 0.5 * (top + bot)])
        else:
            i = int(mg.intersect(x, y))
            top = float(np.ravel(mg.top)[i]) if k == 0 else float(np.asarray(mg.botm)[k - 1].ravel()[i])
            bot = float(np.asarray(mg.botm)[k].ravel()[i])
            d.update(cell2d=i + 1, cellid=[k + 1, i + 1], node=k * mg.ncpl + i + 1,
                     centre=[float(np.ravel(mg.xcellcenters)[i]), float(np.ravel(mg.ycellcenters)[i]), 0.5 * (top + bot)])
        d.update(cell_top=top, cell_bot=bot)
    except Exception:  # noqa: BLE001
        pass
    return d


@_traced
def head_at(ws, x, y, layer=None, z=None, time=None, model=None, interp="cell"):
    """Head (m) at (x, y) in `layer` (0-based) or at elevation z, at `time` (None = last saved). With z: interp="cell"
    (default) reads the cell holding z; interp="linear" interpolates linearly between the centres of the layers
    above and below z (a request phrased by elevation needs no layer index; v2.7). The cell read and its centre
    elevation are printed."""
    if z is not None and interp == "linear":
        return _zlinear(ws, "head", x, y, z, time, model)
    return _value(ws, "head", x, y, layer, z, time, model)


@_traced
def conc_at(ws, x, y, layer=None, z=None, time=None, model=None, interp="cell"):
    """GWT concentration at (x, y) (same arguments as head_at; model= picks one of several GWT models)."""
    if z is not None and interp == "linear":
        return _zlinear(ws, "conc", x, y, z, time, model)
    return _value(ws, "conc", x, y, layer, z, time, model)


@_traced
def temp_at(ws, x, y, layer=None, z=None, time=None, model=None, interp="cell"):
    """GWE temperature (C) at (x, y) (same arguments as head_at)."""
    if z is not None and interp == "linear":
        return _zlinear(ws, "temp", x, y, z, time, model)
    return _value(ws, "temp", x, y, layer, z, time, model)


def _zlinear(ws, what, x, y, z, time, model):
    """Linear in z between the centres of the two layers around z at (x, y) (step 2b MHT03: layer=13 meant the
    cell below the one read). Above the top centre / below the bottom one: that layer's value."""
    mtype, _ = _TXT[what]
    sim, mname = find_sim(ws, mtype, model)
    grb = _grb(sim, mname)
    if R._grb_type(grb) == "DISU":
        raise NotImplementedError("interp='linear' needs a layered grid (DIS or DISV); give layer= on DISU")
    nlay = int(R._grid(grb).nlay)
    zc = []
    for k in range(nlay):
        ci = _cell_info(grb, x, y, k, None)
        zc.append(ci["centre"][2])
    k1 = max([k for k in range(nlay) if zc[k] >= z], default=0)
    k2 = min([k for k in range(nlay) if zc[k] <= z], default=nlay - 1)
    fn = {"head": head_at, "conc": conc_at, "temp": temp_at}[what]
    v1 = float(fn(ws, x, y, layer=k1, time=time, model=model))
    if k2 == k1:
        v, how = v1, f"layer index {k1} (z = {_g(z)} beyond the layer centres: nearest layer)"
    else:
        v2 = float(fn(ws, x, y, layer=k2, time=time, model=model))
        w = (zc[k1] - z) / (zc[k1] - zc[k2])
        v, how = v1 + w * (v2 - v1), (f"linear in z between layer index {k1} (centre {_g(zc[k1])}) and {k2} (centre "
                                       f"{_g(zc[k2])}), weight {_g(w)}")
    _say(f"[{what}] {_g(v)} at x = {_g(x)}, y = {_g(y)}, z = {_g(z)}: {how}")
    _note(point={"x": _jsonable(x), "y": _jsonable(y), "z": _jsonable(z)}, layer_from="z, linear between layer "
          "centres", layers=[k1 + 1, k2 + 1], layer_index=None, layer=None, centres_z=[zc[k1], zc[k2]],
          interpolation=how)
    return v


@_traced
def field(ws, what="head", layer=0, time=None, model=None):
    """(x, y, values) of one layer at `time` (None = last saved; between saved records: linear in time): cell-centre
    coordinates and values, 2D (nrow, ncol) on DIS, 1D on DISV; dry / inactive cells are nan. For questions about
    a position (groundwater divide = x of the largest head, plume front, ...).
        x, y, h = field(ws);  x_divide = x.ravel()[np.nanargmax(h)]"""
    mtype, text = _TXT[what]
    sim, mname = find_sim(ws, mtype, model)
    path = R._oc_file(sim, mname, text)
    grb = _grb(sim, mname)
    if R._grb_type(grb) == "DISU":
        raise NotImplementedError("field() reads DIS and DISV grids")
    mg = R._grid(grb)
    f = R._file(path, text)
    times = np.array(f.get_times(), float)

    def rec(t):
        return np.asarray(f.get_data(totim=float(t)), float).reshape(mg.nlay, -1)[layer]

    if time is None:
        t_used, a = float(times[-1]), rec(times[-1])
    else:
        t = float(time)
        j = int(np.argmin(np.abs(times - t)))
        if abs(times[j] - t) <= 1e-6 * max(1.0, abs(t)):
            t_used, a = float(times[j]), rec(times[j])
        elif times[0] < t < times[-1]:
            lo, hi = float(times[times < t].max()), float(times[times > t].min())
            a = rec(lo) + (rec(hi) - rec(lo)) * (t - lo) / (hi - lo)
            t_used = t
        else:
            raise ValueError(f"t = {t} is outside the saved times {times[0]:g} .. {times[-1]:g}")
    a = np.where(np.abs(a) >= R.DRY, np.nan, a)
    x, y = np.asarray(mg.xcellcenters, float), np.asarray(mg.ycellcenters, float)
    if mg.grid_type == "structured":
        a = a.reshape(mg.nrow, mg.ncol)
    else:
        x, y = x.ravel(), y.ravel()
    tu, lu = _units(sim, mname)
    unit = {"head": lu, "conc": "(model concentration unit)", "temp": "C"}[what]
    _note(file=str(path), variable=text, model=mname, mtype=mtype[:-1], layer=layer + 1, layer_index=layer,
          time=t_used, time_requested=time, times_saved=_tsum(times), unit_note=unit, time_unit=tu)
    if np.all(np.isnan(a)):
        _say(f"[field] {what} layer {layer} at t = {_g(t_used)} {tu}: every cell is dry or inactive")
        return x, y, a
    i, k = int(np.nanargmin(a)), int(np.nanargmax(a))
    xr, yr = x.ravel(), y.ravel()
    _say(f"[field] {what} of layer {layer} at t = {_g(t_used)} {tu} ({Path(path).name}, model '{mname}'): min "
         f"{_g(a.ravel()[i])} {unit} at ({_g(xr[i])}, {_g(yr[i])}), max {_g(a.ravel()[k])} at ({_g(xr[k])}, "
         f"{_g(yr[k])}); {int(np.isnan(a).sum())} dry/inactive of {a.size} cells; x, y = cell centres")
    return x, y, a


@_traced
def drawdown(ws, x, y, t0, t1, layer=None, z=None, model=None):
    """Drawdown h(t0) - h(t1) at (x, y), + = the head FELL. t0 = 0: the initial head; for a steady pre-pumping
    period give its end time (e.g. t0=1.0). Times are model times (d)."""
    with _quiet():
        h0 = head_at(ws, x, y, layer, z, t0, model)
        h1 = head_at(ws, x, y, layer, z, t1, model)
    s = h0 - h1
    _say(f"[drawdown] {_g(s)} m at x = {_g(x)}, y = {_g(y)}: h(t0 = {_g(t0)}) = {_g(h0)} m minus h(t1 = {_g(t1)}) = "
         f"{_g(h1)} m (+ = head fell)")
    if _STACK and _STACK[-1].get("parts"):
        p1 = _STACK[-1]["parts"][-1]
        _note(**{k: p1[k] for k in ("file", "variable", "model", "mtype", "grid", "unit", "time_unit", "point", "layer",
                                    "layer_index", "layer_from", "row", "col", "cell2d", "cellid", "node", "centre",
                                    "cell_top", "cell_bot", "time", "time_how", "times_saved", "interpolation")
                 if k in p1}, time_reference=t0, aggregation="h(t0) - h(t1)")
    return float(s)


def time_origin(sim, mname, t_origin=None) -> tuple[float, str]:
    """(origin, how) for time-valued readers (v2.7, step 2b MSW03: a peak time reported in model time included a
    1-h steady spin-up). t_origin None: the end of the leading steady stress period(s), when the run has a later
    transient one; else 0. A number: that origin."""
    if t_origin is not None:
        return float(t_origin), "given"
    try:
        _, pk = _pkgs(sim, mname)
        sto = next((fn for ft, fn, _ in pk if ft in ("STO6",)), None)
        tdis = next((Path(sim) / l.split()[1] for l in (Path(sim) / "mfsim.nam").read_text().splitlines()
                     if l.split()[:1] and l.split()[0].upper() == "TDIS6"), None)
        per = []
        for name, _, lines in R.pp_blocks(tdis):
            if name == "PERIODDATA":
                per = [float(l.split()[0]) for l in lines if l.split()]
        if sto is None or len(per) < 2:
            return 0.0, "no leading steady period"
        state, states, blocks = "TRANSIENT", [], {}
        for name, hdr, lines in R.pp_blocks(Path(sim) / sto):
            if name == "PERIOD" and hdr:
                blocks[int(hdr[0])] = " ".join(lines).upper()
        for k in range(1, len(per) + 1):
            if k in blocks:
                state = "STEADY" if "STEADY-STATE" in blocks[k] else ("TRANSIENT" if "TRANSIENT" in blocks[k] else state)
            states.append(state)
        n = next((i for i, st in enumerate(states) if st != "STEADY"), None)
        if not n:                                         # first period transient, or every period steady
            return 0.0, "no leading steady period"
        return float(sum(per[:n])), f"end of the leading steady period{'s' if n > 1 else ''} 1..{n}"
    except Exception:  # noqa: BLE001   (unreadable: model time)
        return 0.0, "stress periods not read (model time)"


@_traced
def time_to(ws, x, y, value, what="conc", direction="up", layer=None, z=None, model=None, t_origin=None):
    """First time the head / conc / temp at (x, y) crosses `value` (linear between saved steps; the initial state
    at t = 0 is included). direction: "up" (rises to value), "down" (falls to value) or "any". v2.7: the time is
    counted from t_origin (default: the end of a leading steady period, when a transient one follows; 0
    otherwise; printed): give t_origin=0.0 for model time."""
    mtype, text = _TXT[what]
    sim, mname = find_sim(ws, mtype, model)
    path = R._oc_file(sim, mname, text)
    grb = _grb(sim, mname)
    t, v = R.series_at(path, grb, x, y, text, layer=layer, z=z)
    try:
        a = _initial(sim, mname, mtype)
        if R._grb_type(grb) != "DISU":
            v0 = R._at_xy(a, R._grid(grb), R._layer_of(grb, x, y, layer, z), x, y)
            t, v = np.r_[0.0, t], np.r_[v0, v]
    except (FileNotFoundError, ValueError, NotImplementedError):
        pass
    tu, _ = _units(sim, mname)
    org, ohow = time_origin(sim, mname, t_origin)
    r = R.time_to_threshold(t, v, value, direction) - org
    _say(f"[time_to] {what} at x = {_g(x)}, y = {_g(y)} crosses {_g(value)} ({direction}) at t = {_g(r)} {tu} "
         f"after t = {_g(org)} ({ohow}; model time {_g(r + org)}) (linear between saved steps; {len(t)} records incl. "
         f"t = 0; {Path(path).name}, model '{mname}')")
    _note(time_origin=org, time_origin_how=ohow)
    _note(file=str(path), variable=text, model=mname, mtype=mtype[:-1], grid=R._grb_type(grb), unit=tu,
          threshold=value, direction=direction, records=len(t), times_saved=_tsum(t),
          interpolation="linear in time between saved records; space as head_at", **_cell_info(grb, x, y, layer, z))
    return float(r)


@_traced
def well_head(ws, well=1, time=None, package=None, model=None):
    """WELL-BORE head (m) of MAW well `well` (1-based) from the MAW head file (not the cell head of gwf.hds:
    maw-builder P1); time: nearest saved (None = last)."""
    sim, gname = find_sim(ws, "GWF6", model)
    v = R.maw_head(sim, well=well, time=time, package=package)
    p = R._find(sim, "MAW6", "HEAD", "add head_filerecord to the MAW package (build.maw does)", package)
    hf = R._file(p, "HEAD")
    ts = np.array(hf.get_times())
    tk = ts[-1] if time is None else ts[np.argmin(np.abs(ts - float(time)))]
    tu, lu = _units(sim, gname)
    _say(f"[well_head] {_g(v)} {lu} = bore head of MAW well {well} at t = {_g(tk)} {tu} "
         f"({'last saved' if time is None else 'nearest saved'}; {Path(p).name})")
    _note(file=str(p), variable="HEAD (MAW well bore)", model=gname, mtype="GWF", well=well, package=package,
          time=float(tk), time_requested=time, time_how="last saved" if time is None else "nearest saved",
          times_saved=_tsum(ts), unit=lu, time_unit=tu)
    return float(v)


# ============================================================================ pumped water
def _flow_sim(ws, tsim, tname):
    """GWF simulation folder + name coupled to a transport model (same simulation, else the only GWF below ws)."""
    gw = [mn for mt, mn, _ in R._models(tsim) if mt == "GWF6"]
    if len(gw) == 1:
        return tsim, gw[0]
    return find_sim(ws, "GWF6")


def _extraction(fsim, gname, pkg, time, well=None):
    """(extracted volume rate > 0, saved time) of a WEL or MAW package at the saved time nearest `time`."""
    _, pk = _pkgs(fsim, gname)
    ent = [(ft, fn, pn) for ft, fn, pn in pk if pn.upper() == pkg.upper()]
    if not ent:
        raise KeyError(f"no package {pkg!r} in GWF model {gname}: {[p[2] for p in pk]}")
    ft, fn, pn = ent[0]
    if ft == "MAW6":
        fo = R._fileout(fsim, fn)
        if "BUDGET" in fo:
            cb = R._cbc(fo["BUDGET"])
            recs = {}
            for term in ("RATE", "FW-RATE", "CONSTANT"):
                for tt, _, d in R._cbc_records(cb, term):
                    for n, q in zip(np.asarray(d["node"]), np.asarray(d["q"], float)):
                        if well is None or int(n) == int(well):
                            recs[tt] = recs.get(tt, 0.0) + (q if q < 0 else 0.0)
            ts = np.array(sorted(recs))
            tk = ts[-1] if time is None else ts[np.argmin(np.abs(ts - float(time)))]
            return -recs[tk], float(tk)
        text = "MAW"
    elif ft == "WEL6":
        text = "WEL"
    else:
        raise ValueError(f"{pkg} is a {ft[:-1]} package: pumped() reads WEL and MAW packages")
    cbc = R._oc_file(fsim, gname, "BUDGET")
    rec = R._cbc_records(R._cbc(cbc), text, package=pkg)
    if not rec:
        raise KeyError(f"no {text} record of {pkg} in {cbc}")
    ts = np.array([r[0] for r in rec])
    k = len(ts) - 1 if time is None else int(np.argmin(np.abs(ts - float(time))))
    d = rec[k][2]
    q = np.asarray(d["q"], float)
    if well is not None:
        q = q[np.asarray(d["node2"]) == int(well)] if ft == "WEL6" else q
    out = -q[q < 0].sum() if ft == "WEL6" else max(0.0, -q.sum())
    return float(out), float(ts[k])


@_traced
def pumped(ws, packages, time=None, model=None, wells=None, quiet=False):
    """Flow-weighted concentration (GWT) or temperature (GWE) of the water EXTRACTED by WEL and/or MAW packages
    (pnames, e.g. ["WEL-1", "WEL-2"] or "MAW-1") at `time` (nearest saved budget time; None = last):
    sum(C_i * Q_i) / sum(Q_i) over the packages, Q_i = the volume each extracts. wells: 1-based entries of a
    single package. model: the GWT/GWE model name when there are several."""
    pk = [packages] if isinstance(packages, str) else list(packages)
    mt, tsim, tname = _transport(ws, model)
    fsim, gname = _flow_sim(ws, tsim, tname)
    wl = [None] if wells is None else list(np.atleast_1d(wells))
    if wells is not None and len(pk) > 1:
        raise ValueError("wells= selects entries of ONE package")
    num = den = 0.0
    parts, tk = [], None
    for p in pk:
        for w in wl:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                c = R.pumped_concentration(tsim, p, time=time, model=tname, well=w)
            q, tk = _extraction(fsim, gname, p, time, w)
            num += c * q
            den += q
            parts.append(f"{p}{'' if w is None else f' well {w}'}: {_g(c)} x {_g(q)} m3/d")
    if den <= 0:
        raise ValueError(f"{pk} extract no water at t = {tk}")
    v = num / den
    tu, _ = _units(tsim, tname)
    if not quiet:
        unit = "C" if mt == "GWE6" else "(model concentration unit)"
        _say(f"[pumped] {_g(v)} {unit} = flow-weighted {'temperature' if mt == 'GWE6' else 'concentration'} of the "
             f"water extracted at t = {_g(tk)} {tu} by " + "; ".join(parts) + f" ({mt[:-1]} model '{tname}')")
    _note(file=str(R._oc_file(fsim, gname, "BUDGET")), variable="TEMPERATURE" if mt == "GWE6" else "CONCENTRATION",
          model=tname, mtype=mt[:-1], flow_model=gname, packages=pk, wells=wells, time=tk, time_requested=time,
          time_how="last saved budget" if time is None else "nearest saved budget time",
          aggregation="flow-weighted mean sum(C_i Q_i) / sum(Q_i) over the extracting entries", terms=parts,
          unit="C" if mt == "GWE6" else None, time_unit=tu)
    return float(v)


def _transport(ws, model):
    sims = []
    for mt in ("GWT6", "GWE6"):
        try:
            sims.append((mt,) + find_sim(ws, mt, model))
        except FileNotFoundError:
            pass
    if not sims:
        raise FileNotFoundError(f"no GWT or GWE model below {ws}")
    if len(sims) > 1:
        raise ValueError("both GWT and GWE models: pass model=<name>")
    return sims[0]


def _near(times, t):
    k = int(np.argmin(np.abs(times - t)))
    return k if abs(times[k] - t) <= 1e-6 * max(1.0, abs(t)) else None


@_traced
def pumped_series(ws, packages, model=None, wells=None):
    """(times, values) of pumped() at every saved step, read in one pass: water extracted by a WEL (or a MAW
    without MWT/MWE) leaves at the concentration / temperature of its cell, so the mix is sum(C_cell |q|) /
    sum(|q|) over the extracting entries; a MAW with MWT/MWE uses the well concentration file weighted by the
    MAW RATE. nan where nothing is extracted."""
    pk = [packages] if isinstance(packages, str) else list(packages)
    mt, tsim, tname = _transport(ws, model)
    fsim, gname = _flow_sim(ws, tsim, tname)
    key = "TEMPERATURE" if mt == "GWE6" else "CONCENTRATION"
    cfile = R._oc_file(tsim, tname, key)
    cf = R._file(cfile, key)
    ct = np.array(cf.get_times(), float)
    call = np.asarray(cf.get_alldata(), float).reshape(len(ct), -1)
    _, tpk = _pkgs(tsim, tname)
    _, fpk = _pkgs(fsim, gname)
    num, den = {}, {}
    wl = None if wells is None else set(int(w) for w in np.atleast_1d(wells))
    for p in pk:
        ent = [(ft, fn) for ft, fn, pn in fpk if pn.upper() == p.upper()]
        if not ent:
            raise KeyError(f"no package {p!r} in GWF model {gname}")
        ft, fn = ent[0]
        apt = [fn2 for ft2, fn2, pn2 in tpk if ft2 in ("MWT6", "MWE6")
               and R._fileout(tsim, fn2).get("FLOW_PACKAGE_NAME", pn2).upper() == p.upper()]
        if apt:                                          # MAW with MWT / MWE: well concentrations x MAW rates
            fo = R._fileout(tsim, apt[0])
            if key not in fo:
                raise FileNotFoundError(f"{apt[0]} writes no {key.lower()} file: use pumped() per time")
            wf = R._file(fo[key], key)
            wt = np.array(wf.get_times(), float)
            wc = np.asarray(wf.get_alldata(), float).reshape(len(wt), -1)
            mb = R._fileout(fsim, fn).get("BUDGET")
            if mb is None:
                raise FileNotFoundError(f"MAW package {p} needs budget_filerecord")
            cb = R._cbc(mb)
            for term in ("RATE", "FW-RATE", "CONSTANT"):
                for t, _, d in R._cbc_records(cb, term):
                    k = _near(wt, t)
                    if k is None:
                        continue
                    for n, q in zip(np.asarray(d["node"]), np.asarray(d["q"], float)):
                        if q < 0 and (wl is None or int(n) in wl):
                            num[t] = num.get(t, 0.0) + wc[k, int(n) - 1] * -q
                            den[t] = den.get(t, 0.0) - q
            continue
        if ft not in ("WEL6", "MAW6"):
            raise ValueError(f"{p} is a {ft[:-1]} package: pumped_series reads WEL and MAW packages")
        cb = R._cbc(R._oc_file(fsim, gname, "BUDGET"))
        for t, _, d in R._cbc_records(cb, "WEL" if ft == "WEL6" else "MAW", package=p):
            k = _near(ct, t)
            if k is None:
                continue
            q = np.asarray(d["q"], float)
            node = np.asarray(d["node"], int)
            sel = q < 0
            if wl is not None and ft == "WEL6":
                sel &= np.isin(np.asarray(d["node2"], int), list(wl))
            num[t] = num.get(t, 0.0) + float(np.sum(call[k, node[sel] - 1] * -q[sel]))
            den[t] = den.get(t, 0.0) - float(np.sum(q[sel]))
    ts = np.array(sorted(den), float)
    vals = np.array([num[t] / den[t] if den[t] > 0 else np.nan for t in sorted(den)], float)
    _note(file=str(cfile), variable=key, model=tname, mtype=mt[:-1], flow_model=gname, packages=pk, wells=wells,
          aggregation="flow-weighted mean over the extracting entries, at every saved step",
          unit="C" if mt == "GWE6" else None, time_unit=_units(tsim, tname)[0])
    return ts, vals


@_traced
def time_to_pumped(ws, value, packages, direction="down", model=None, wells=None, t_origin=None):
    """First time the flow-weighted C (or T) of the water extracted by `packages` crosses `value` (linear between
    saved steps). direction "down" (falls to value, e.g. clean-up) or "up" (breakthrough). Counted from t_origin
    (as time_to; v2.7)."""
    t, v = pumped_series(ws, packages, model, wells)
    ok = ~np.isnan(v)
    gsim, gname = find_sim(ws, "GWF6", None)
    org, ohow = time_origin(gsim, gname, t_origin)
    r = R.time_to_threshold(t[ok], v[ok], value, direction) - org
    _say(f"[time_to_pumped] pumped value of {packages} crosses {_g(value)} ({direction}) at t = {_g(r)} after t = "
         f"{_g(org)} ({ohow}; model time {_g(r + org)}) (model time units; linear between {int(ok.sum())} saved "
         f"steps, first {_g(v[ok][0])}, last {_g(v[ok][-1])})")
    _note(time_origin=org, time_origin_how=ohow)
    if _STACK and _STACK[-1].get("parts"):
        p1 = _STACK[-1]["parts"][-1]
        _note(**{k: p1[k] for k in ("file", "variable", "model", "mtype", "flow_model", "time_unit") if k in p1},
              unit=p1.get("time_unit"), threshold=value, direction=direction, records=int(ok.sum()),
              aggregation="first crossing of the flow-weighted mean, linear between saved steps")
    return float(r)


# ============================================================================ budgets
@_traced
def budget(ws, term, t0=None, t1=None, package=None, model=None, mtype="GWF6", include_mvr=True):
    """One budget term of a model: the RATE at the saved time nearest t0 (None: last saved), or, with t1, the
    VOLUME / MASS / ENERGY over [t0, t1] (t0 default 0). Sign: + = INTO the model cells (MF6 IN column), so
    pumping and outflow to a boundary are negative. term: "WEL", "CHD", "RCHA" (or "RCH"), "RIV", "GHB",
    "DRN", "STO-SS", "STO-SY", "MAW", "SFR", "LAK", "UZF-GWRCH", ...; package: one pname ("CHD-2").
    mtype: "GWF6" (default), "GWT6" (mass, term e.g. "SSM" / "CNC" via the .lst) or "GWE6".
    v2.7: when the budget file also holds "<term>-TO-MVR" (the part a provider hands to the mover: mvr-builder P7),
    it is printed and, with include_mvr=True (default), added (step 2b HPK03: the drain seepage was all in
    DRN-TO-MVR, DRN alone gave 6.5e-10 m3)."""
    sim, mname = find_sim(ws, mtype, model)
    cbc = R._oc_file(sim, mname, "BUDGET")
    if cbc is None or not Path(cbc).exists():
        raise FileNotFoundError(f"model {mname} saves no budget file: add BUDGET to OC")
    tu, lu = _units(sim, mname)
    kw = dict(package=package)
    try:
        net = R.budget_term(cbc, term, t0, t1, part="net", **kw)
        pin = R.budget_term(cbc, term, t0, t1, part="in", **kw)
        pout = R.budget_term(cbc, term, t0, t1, part="out", **kw)
        src = Path(cbc).name
    except (KeyError, ValueError) as e:
        lst = Path(sim) / f"{mname}.lst"
        if not lst.exists():
            raise
        net = R.budget_term(lst, term, t0, t1, part="net", **kw)
        pin = R.budget_term(lst, term, t0, t1, part="in", **kw)
        pout = R.budget_term(lst, term, t0, t1, part="out", **kw)
        src = f"{lst.name} (budget file: {e})"
    ra = R._cbc(cbc).recordarray
    mvr = None
    texts = {R._txt(t).upper() for t in ra["text"]}
    if f"{str(term).upper()}-TO-MVR" in texts:
        try:
            mvr = (R.budget_term(cbc, f"{term}-TO-MVR", t0, t1, part="net", **kw),
                   R.budget_term(cbc, f"{term}-TO-MVR", t0, t1, part="in", **kw),
                   R.budget_term(cbc, f"{term}-TO-MVR", t0, t1, part="out", **kw))
        except (KeyError, ValueError):
            mvr = None
    if mvr is not None and include_mvr:
        net, pin, pout = net + mvr[0], pin + mvr[1], pout + mvr[2]
    pk = sorted({R._txt(p) for p, t in zip(ra["paknam2"], ra["text"])
                 if R._txt(t).upper() in (str(term).upper(), str(R._BUDGET_ALIAS.get(str(term).upper(), "")))})
    q = {"GWF6": ("m3", "m3/d"), "GWT6": ("mass", "mass/d"), "GWE6": ("J", "J/d")}[mtype]
    pin, pout = pin + 0.0, pout + 0.0
    if t1 is None:
        ts = np.unique(ra["totim"])
        tsel = ts[-1] if t0 is None else ts[np.argmin(np.abs(ts - float(t0)))]
        how = "last saved" if t0 is None else ("saved" if abs(tsel - float(t0)) < 1e-9 * max(1, abs(t0))
                                               else f"nearest saved to {_g(t0)}")
        what = f"rate at t = {_g(tsel)} {tu} ({how}): {_g(net)} {q[1]}"
    else:
        what = f"total over [{_g(0.0 if t0 is None else t0)}, {_g(t1)}] {tu}: {_g(net)} {q[0]}"
    pk = [x for x in pk if x]
    _say(f"[budget] {term}" + (f" package {package}" if package else (f" (all packages: {pk})" if pk else ""))
         + f" of {mtype[:-1]} "
         f"'{mname}', {what} (in {_g(pin)}, out {_g(pout)}); + = into the model cells; from {src}"
         + ("" if mvr is None else f"; {term}-TO-MVR {_g(mvr[0])} " + ("INCLUDED (include_mvr=True: the part "
            "handed to the mover)" if include_mvr else "NOT included (include_mvr=False)")))
    _note(include_mvr=bool(include_mvr), to_mvr=None if mvr is None else _jsonable(mvr[0]))
    qu = {"GWF6": ({"m": "m3", "ft": "ft3", "cm": "cm3"}.get(lu), lu), "GWT6": (None, None), "GWE6": ("J", None)}[mtype]
    _note(file=str(cbc) if "(budget file" not in src else str(Path(sim) / f"{mname}.lst"), variable=str(term).upper(),
          model=mname, mtype=mtype[:-1], package=package, packages_found=pk, part_in=pin, part_out=pout,
          kind="rate" if t1 is None else "volume", time=float(tsel) if t1 is None else None,
          time_requested=t0 if t1 is None else None, interval=None if t1 is None else [0.0 if t0 is None else t0, t1],
          time_how=how if t1 is None else "integral of the saved rates over the interval",
          aggregation="sum over the package entries, + = into the model cells (net = in - out)", time_unit=tu,
          unit=(f"{qu[0]}/{tu}" if qu[0] and t1 is None else qu[0]) if tu in ("d", "s", "min", "h", "yr") else None)
    return float(net)


# ============================================================================ particles
def _track(ws, model=None):
    sim, mname = find_sim(ws, "PRT6", model)
    p = R._oc_file(sim, mname, "TRACKCSV")
    if p is None or not Path(p).exists():
        raise FileNotFoundError(f"PRT model {mname} writes no track csv: OC trackcsv_filerecord (build.add_prt does)")
    import pandas as pd
    return sim, mname, Path(p), pd.read_csv(p)


def _package_icells(ws, pname, gwf_model=None):
    """1-based node numbers (icell) of the cells of a GWF package (list packages: first PERIOD block; MAW, LAK:
    CONNECTIONDATA; SFR: PACKAGEDATA)."""
    sim, gname = find_sim(ws, "GWF6", gwf_model)
    _, pk = _pkgs(sim, gname)
    ent = [(ft, fn) for ft, fn, pn in pk if pn.upper() == pname.upper()]
    if not ent:
        raise KeyError(f"no package {pname!r} in GWF model {gname}: {[p[2] for p in pk]}")
    ft, fn = ent[0]
    import flopy
    gf = flopy.mf6.utils.MfGrdFile(str(_grb(sim, gname)), verbose=False)
    gt = gf.grid_type.upper()
    nd = {"DIS": 3, "DISV": 2, "DISU": 1}[gt]
    blocks = R.pp_blocks(Path(sim) / fn)
    skip = {"MAW6": 2, "LAK6": 2, "SFR6": 1}.get(ft, 0)
    want = {"MAW6": "CONNECTIONDATA", "LAK6": "CONNECTIONDATA", "SFR6": "PACKAGEDATA"}.get(ft, "PERIOD")
    rows = next((ls for name, hdr, ls in blocks if name == want), None)
    if rows is None:
        raise ValueError(f"no {want} block in {fn}")
    cells = set()
    for l in rows:
        t = l.split()
        if len(t) < skip + nd or t[skip].upper() == "NONE":
            continue
        try:
            c = [int(v) for v in t[skip:skip + nd]]
        except ValueError:
            continue
        if gt == "DIS":
            cells.add((c[0] - 1) * gf.nrow * gf.ncol + (c[1] - 1) * gf.ncol + c[2])
        elif gt == "DISV":
            cells.add((c[0] - 1) * gf.ncpl + c[1])
        else:
            cells.add(c[0])
    return cells


def _select_end(ws, df, package, zone, box, cells, gwf_model):
    end = df[df["ireason"] == 3]
    if sum(x is not None for x in (package, zone, box, cells)) > 1:
        raise ValueError("give one of package=, zone=, box=, cells=")
    if package is not None:
        ic = _package_icells(ws, package, gwf_model)
        return end[end["icell"].isin(ic)], f"ending in the {len(ic)} cells of {package}"
    if zone is not None:
        return end[end["izone"] == int(zone)], f"ending in izone {zone}"
    if box is not None:
        x0, x1, y0, y1 = box
        m = (end["x"] >= x0) & (end["x"] <= x1) & (end["y"] >= y0) & (end["y"] <= y1)
        return end[m], f"ending inside x {x0}..{x1}, y {y0}..{y1}"
    if cells is not None:
        return end[end["icell"].isin(set(int(c) for c in cells))], f"ending in icells {sorted(cells)[:5]}..."
    return end, "terminated"


@_traced
def capture(ws, package=None, zone=None, box=None, cells=None, model=None, gwf_model=None):
    """Fraction of the released PRT particles whose END point (ireason 3) is in the cells of a GWF package
    (package="WEL-1", "DRN-1", "MAW-1"), in izone `zone`, in box=(xmin, xmax, ymin, ymax), or in 1-based icells.
    A particle is (iprp, irpt, trelease) (prt-builder P8)."""
    sim, mname, p, df = _track(ws, model)
    nrel = len(df[["iprp", "irpt", "trelease"]].drop_duplicates())
    sel, how = _select_end(ws, df, package, zone, box, cells, gwf_model)
    nend = int((df["ireason"] == 3).sum())
    f = len(sel) / nrel if nrel else float("nan")
    _say(f"[capture] {_g(f)} = {len(sel)} of {nrel} released particles {how} ({nend} terminated; {p.name}, "
         f"PRT model '{mname}')")
    _note(file=str(p), variable="PRT track (ireason 3 = terminated)", model=mname, mtype="PRT", selection=how,
          n_selected=len(sel), n_released=nrel, n_terminated=nend, unit="1",
          aggregation="particles ending in the selection / particles released")
    return float(f)


@_traced
def travel_times(ws, package=None, zone=None, box=None, cells=None, unit="d", year_days=365.25, model=None,
                 gwf_model=None):
    """Statistics of the travel time t - trelease of the particles that END where selected (as in capture();
    nothing selected: every terminated particle). unit "d" or "yr" (year_days long). Returns dict n, min, p10,
    median, mean, p90, max (nan when n = 0)."""
    sim, mname, p, df = _track(ws, model)
    sel, how = _select_end(ws, df, package, zone, box, cells, gwf_model)
    tt = (sel["t"] - sel["trelease"]).to_numpy(float)
    f = {"d": 1.0, "yr": 1.0 / year_days, "y": 1.0 / year_days}[unit]
    tt = tt * f
    if len(tt):
        st = dict(n=len(tt), min=float(tt.min()), p10=float(np.percentile(tt, 10)), median=float(np.median(tt)),
                  mean=float(tt.mean()), p90=float(np.percentile(tt, 90)), max=float(tt.max()))
    else:
        st = dict(n=0, min=math.nan, p10=math.nan, median=math.nan, mean=math.nan, p90=math.nan, max=math.nan)
    ul = "d" if unit == "d" else f"yr of {year_days:g} d"
    _say(f"[travel_times] {st['n']} particles {how}: min {_g(st['min'])}, median {_g(st['median'])}, mean "
         f"{_g(st['mean'])}, max {_g(st['max'])} {ul} (t - trelease; {p.name})")
    _note(file=str(p), variable="PRT track: t - trelease of the terminated particles", model=mname, mtype="PRT",
          selection=how, n_selected=len(tt), unit="d" if unit == "d" else "yr", year_days=year_days,
          aggregation="statistic over the selected particles")
    return st


# ============================================================================ answer.json
def _clean_value(k, v):
    if v is None:
        _say(f"  NOTE {k} = null (only right if the answer really is 'none')")
        return None
    if isinstance(v, (bool, np.bool_)):
        raise TypeError(f"{k}: {v!r} is a bool, not a number")
    if isinstance(v, (np.integer, np.floating)):
        v = v.item()
    if isinstance(v, np.ndarray) and v.size == 1:
        v = v.item()
    if isinstance(v, str):
        raise TypeError(f"{k}: {v!r} is a string; write the number (convert units first with units.py)")
    if not isinstance(v, (int, float)):
        raise TypeError(f"{k}: {type(v).__name__} is not a number")
    if not math.isfinite(v):
        raise ValueError(f"{k} = {v}: not a finite number (dry cell 1e30, nan or inf?)")
    if abs(v) >= 1e29:
        raise ValueError(f"{k} = {v}: that is MF6's dry/inactive marker, not a result")
    return float(v) if isinstance(v, float) else int(v)


class UntracedAnswer(ValueError):
    """write_answer refused a value that no recorded reading or note_provenance entry gives."""


def _hand_entry_for(old, value) -> bool:
    """old is a note_provenance entry (with readings, or a stated computation: a searched or fitted input) for this
    value (or one that stated no value)."""
    if not isinstance(old, dict) or old.get("auto") or not (old.get("readings") or old.get("computed")):
        return False
    v = old.get("value")
    if v is None or value is None:
        return True
    try:
        return abs(float(v) - float(value)) <= 1e-12 * max(abs(float(value)), 1e-300) or _rounded(float(v), float(value))
    except (TypeError, ValueError):
        return False


def _untraced(ws, raw, clean, file) -> list:
    """Keys whose value is tied neither to an answer.py reading (a Reading, or a logged reading it matches: exactly,
    rounded, with a unit factor, the sum / difference / mean of two) nor to a note_provenance entry."""
    folder = Path(ws)
    pf = folder / (PROV_FILE if file == "answer.json" else f"{Path(file).stem}_provenance.json")
    _flush(folder)
    readings = _logged_readings(folder)
    d = _read_prov(pf)
    hand = d.get("keys") if isinstance(d.get("keys"), dict) else {}
    out = []
    for k, v in raw.items():
        c = clean[k]
        if c is None or (isinstance(v, Reading) and v.refs):
            continue
        if _hand_entry_for(hand.get(k), c) or match_value(c, readings, k):
            continue
        out.append(k)
    return out


def _find_request(ws) -> Path | None:
    """WS/.request.md, or the one in the nearest of the 3 folders above (as finish_gate.py finds it)."""
    d = Path(ws).resolve()
    for _ in range(4):
        if (d / ".request.md").is_file():
            return d / ".request.md"
        if d.parent == d:
            break
        d = d.parent
    return None


def _placement_template(ws) -> Path | None:
    """WS/placement.json as a template when neither WS (the request's folder) nor the answer's folder holds one: one
    entry per feature the request names, "location" and "package" left empty for the solver to fill (finish_gate
    treats an unfilled entry as a missing statement). None written when the request names no feature (the gate then
    asks for placement.json or the trace.json answer). Returns the path written, or None."""
    req = _find_request(ws)
    if req is None:
        return None
    top = req.parent
    if (top / "placement.json").exists() or (Path(ws) / "placement.json").exists():
        return None
    try:
        import statement_util as SU
        text = req.read_text(errors="replace")
        feats = SU.request_features(text)
        sent = SU.feature_sentences(text)
    except Exception:  # noqa: BLE001
        return None
    if not feats:          # nothing named: no template (an empty one would read as "places no features")
        return None
    data = {"note": "TEMPLATE written by answer.write_answer: fill \"location\" (point, side, line, polygon or cells) "
                    "and \"package\" (and \"values\") for every feature the request places, delete entries for words "
                    "that place nothing; an entry left unfilled counts as a missing statement (format: "
                    "skills_v2/tools/placement_statement.py)",
            "features": [{"name": f, "request": sent.get(f, ""), "location": "", "package": "", "values": {}}
                         for f in feats]}
    out = top / "placement.json"
    try:
        out.write_text(json.dumps(data, indent=1))
    except OSError:
        return None
    _say(f"[placement] {out}: a template with {len(feats)} feature(s) the request names ({', '.join(feats[:6])}): "
         "fill location and package for each placed feature, delete the others")
    return out


def write_answer(ws, values, keys=None, file="answer.json", merge=True):
    """Write {key: number} to WS/answer.json after checking each value is a finite number (not a string, nan,
    inf, a list or the 1e30 dry marker). merge=True keeps keys already in the file. keys: the keys the task asks
    for; a missing one is an error, an extra one a note. Also records where each value comes from in
    WS/answer_provenance.json (see Provenance above; one "[provenance]" line per key). Returns the path.
    v2.7: refuses (UntracedAnswer, nothing written) a value that no answer.py reading gives (the Reading itself,
    arithmetic on it, or a logged reading it matches) and no note_provenance entry describes: call
    note_provenance(ws, key, reads) first for a value read by other code. When the request's folder has no
    placement.json, writes a template there listing the features the request names (fill it in)."""
    raw = dict(values)
    out = {k: _clean_value(k, v) for k, v in raw.items()}
    if not _OFF[0]:
        bad = _untraced(ws, raw, out, file)
        if bad:
            raise UntracedAnswer(
                f"write_answer refused (answer.json not written): {', '.join(f'{k} = {out[k]!r}' for k in bad)} "
                "cannot be tied to a recorded reading. Read each answer with answer.py (head_at, conc_at, temp_at, "
                "drawdown, budget, pumped, time_to, capture, travel_times, ...) and pass the value it returns "
                "(arithmetic on it is kept), or, for a value read with flopy, mf6_read or your own code, first "
                "describe the read with note_provenance(ws, key, [dict(file=..., variable=..., cell=[layer, row, "
                "col], time=...)], ...) (format: the answer.py docstring; computed=\"<how>\" for a fitted or searched "
                "value), then call write_answer again")
    p = Path(ws) / file
    old = {}
    if merge and p.exists():
        try:
            old = json.loads(p.read_text())
        except json.JSONDecodeError:
            old = {}
    data = {**old, **out}
    if keys is not None:
        miss = [k for k in keys if k not in data]
        if miss:
            raise KeyError(f"answer is missing keys {miss}")
        extra = [k for k in data if k not in keys]
        if extra:
            _say(f"  NOTE keys not asked for: {extra}")
    tmp = p.with_suffix(p.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2))
    os.replace(tmp, p)
    _say(f"[write_answer] {p}: {json.dumps(data)}")
    if not _OFF[0]:
        try:
            _write_provenance(Path(ws), raw, out, file)
        except Exception as e:  # noqa: BLE001   (answer.json is written; provenance must not break it)
            _say(f"  NOTE provenance not recorded ({type(e).__name__}: {e})")
        if file == "answer.json":
            try:
                _placement_template(ws)
            except Exception:  # noqa: BLE001
                pass
    return p


# ============================================================================ helpers
class _quiet:
    def __enter__(self):
        global _say
        self._old = _say
        _say = lambda m: None  # noqa: E731
        return self

    def __exit__(self, *a):
        global _say
        _say = self._old
        return False


def _num(s):
    return None if s.lower() in ("null", "none") else float(s)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Read answers from an MF6 workspace (see the module docstring).")
    sp = ap.add_subparsers(dest="cmd", required=True)

    def pt(p):
        p.add_argument("ws")
        p.add_argument("x", type=float)
        p.add_argument("y", type=float)
        p.add_argument("--layer", type=int)
        p.add_argument("--z", type=float)
        p.add_argument("--model")

    for c in ("head", "conc", "temp"):
        p = sp.add_parser(c)
        pt(p)
        p.add_argument("--time", type=float)
    p = sp.add_parser("drawdown")
    pt(p)
    p.add_argument("--t0", type=float, required=True)
    p.add_argument("--t1", type=float, required=True)
    p = sp.add_parser("well-head")
    p.add_argument("ws")
    p.add_argument("--well", type=int, default=1)
    p.add_argument("--time", type=float)
    p.add_argument("--package")
    p = sp.add_parser("time-to")
    pt(p)
    p.add_argument("value", type=float)
    p.add_argument("--what", default="conc", choices=["conc", "head", "temp"])
    p.add_argument("--direction", default="up", choices=["up", "down", "any"])
    p = sp.add_parser("pumped")
    p.add_argument("ws")
    p.add_argument("packages", nargs="+")
    p.add_argument("--time", type=float)
    p.add_argument("--model")
    p = sp.add_parser("time-to-pumped")
    p.add_argument("ws")
    p.add_argument("value", type=float)
    p.add_argument("packages", nargs="+")
    p.add_argument("--direction", default="down", choices=["up", "down", "any"])
    p.add_argument("--model")
    p = sp.add_parser("budget")
    p.add_argument("ws")
    p.add_argument("term")
    p.add_argument("--package")
    p.add_argument("--model")
    p.add_argument("--mtype", default="GWF6", choices=["GWF6", "GWT6", "GWE6"])
    p.add_argument("--t0", type=float)
    p.add_argument("--t1", type=float)
    for c in ("capture", "travel"):
        p = sp.add_parser(c)
        p.add_argument("ws")
        p.add_argument("--package")
        p.add_argument("--zone", type=int)
        p.add_argument("--box", type=float, nargs=4)
        if c == "travel":
            p.add_argument("--unit", default="d", choices=["d", "yr"])
            p.add_argument("--year-days", type=float, default=365.25)
    p = sp.add_parser("write")
    p.add_argument("ws")
    p.add_argument("pairs", nargs="+", help="key=value")
    a = ap.parse_args(argv)
    try:
        if a.cmd in ("head", "conc", "temp"):
            {"head": head_at, "conc": conc_at, "temp": temp_at}[a.cmd](a.ws, a.x, a.y, a.layer, a.z, a.time, a.model)
        elif a.cmd == "drawdown":
            drawdown(a.ws, a.x, a.y, a.t0, a.t1, a.layer, a.z, a.model)
        elif a.cmd == "well-head":
            well_head(a.ws, a.well, a.time, a.package)
        elif a.cmd == "time-to":
            time_to(a.ws, a.x, a.y, a.value, a.what, a.direction, a.layer, a.z, a.model)
        elif a.cmd == "pumped":
            pumped(a.ws, a.packages, a.time, a.model)
        elif a.cmd == "time-to-pumped":
            time_to_pumped(a.ws, a.value, a.packages, a.direction, a.model)
        elif a.cmd == "budget":
            budget(a.ws, a.term, a.t0, a.t1, a.package, a.model, a.mtype)
        elif a.cmd == "capture":
            capture(a.ws, a.package, a.zone, a.box)
        elif a.cmd == "travel":
            travel_times(a.ws, a.package, a.zone, a.box, unit=a.unit, year_days=a.year_days)
        elif a.cmd == "write":
            d = {}
            for s in a.pairs:
                k, _, v = s.partition("=")
                d[k] = _num(v)
            write_answer(a.ws, d)
    except (ValueError, KeyError, FileNotFoundError, TypeError, NotImplementedError) as e:
        print(f"ERROR: {e}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
