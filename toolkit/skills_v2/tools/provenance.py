"""Output-provenance check: was each answer read where, when and in what unit the request asks, and does the MF6
output still give it?

The solver's part is WS/answer_provenance.json: one entry per answer key saying which output file, variable,
cell (or well, package, particles), simulated time, interpolation, unit conversion and aggregation the value comes
from. answer.py writes it by itself (write_answer); values read with other code need an entry by hand
(answer.note_provenance; the format is in the answer.py docstring). This tool:
  1. re-reads every key from the MF6 output with its provenance (the answer.py call again, or the file, cell and
     time written by hand), applies the recorded arithmetic (unit conversion, mean, difference, rounding) and
     requires the result to equal the number in answer.json: [FAIL] when it does not (a value typed by hand, read
     before the model was rerun, or from another run). A hand reading of a budget record with named fields reads
     the field its "part" names (DATA-SPDIS: qx, qy, qz; DATA-SAT: sat; a package's auxiliary variable); without
     "part", a DATA-* record's fields are all candidates and the key passes when one gives the answer. A re-read
     the tool cannot do or cannot interpret (file or folder gone, no such record, time or field; several fields
     none of which gives the answer; FLOW-JA-FACE by cell, one flow per connection, whose re-read sum differs) is a
     [WARN] "provenance:reread:<key>" to fix or answer, never a FAIL (v2.6.2): FAIL only when the tool re-reads
     the value and it differs. A re-read that raises an error (a toolkit bug) is an [ERROR] line, not blocking;
  2. compares the provenance with the request (WS/.request.md), [WARN] on a mismatch:
     layer  the request states a layer ("layer 2": 1-based) or an elevation ("z = -15 m"): the layer read must be
            that layer, or one holding z or whose centre is one of the two nearest to z (interpolation between
            centres). A layer one off from the stated one is reported as a 0- vs 1-based slip (answer.py: layer= is
            0-based, the request and the MF6 input files count from 1);
     point  the request states x, y ("x = 750 m", "(1225, 1425)", a named well defined with its coordinates): the
            cell read must hold that point (x alone: the same column, or within half a cell);
     time   the request states a time ("after 180 days", "t = 2 d", "day 365", "at 10 yr", a time in the key name
            such as _180d_ or _year10_): the time read must equal it (years of 365.25 or 365 d), or equal it counted
            from the end of the first stress period (a spin-up) or from the start of the first transient period
            (365 days after a 1-day steady period: t = 366), or, for a time stated after an event ("15 minutes
            after the switch"), from the start of any later period; and it must lie within the saved output;
            Not compared (INFO): a reading of a package's own output (a lake / LKE, stream reach, MAW well file:
            a feature value, not a cell) for place and layer; the time of a "computed" value whose computation
            fixes no single time (a maximum over days, a cumulative volume). Times are in the model's TDIS
            TIME_UNITS (an OLF model in seconds);
     unit   the unit at the end of the key name (_m3_per_d, _L_per_s, _C, _mg_per_L, _yr): the factor applied to
            the reading must convert its model unit into it;
     missing  no provenance and no answer.py reading that gives the number;
     computed an entry with "computed": "<how>" (a peak refined by a parabola, a search result, a fit): its
            readings are re-read (FAIL when the output changed), the computation is not, so it is a WARN to answer.
     Each WARN is answered in WS/trace.json under the key printed, "provenance:<aspect>:<answer key>" (one line, 8
     characters or more, e.g. "the request's x is measured from the river; the model's origin is 5 m west").
Nothing here uses reference answers; the request is only parsed for explicit numbers (no language model).

Usage:
  python skills_v2/tools/provenance.py WS [--keys K1 K2 ...] [--request FILE] [--trace FILE] [--prov FILE] [--strict]
                                          [--json OUT]
  --keys    the answer keys to check (default: every numeric key of WS/answer.json)
  --prov    the provenance file (default WS/answer_provenance.json; finish_gate.py also uses one next to the
            answer's simulation)
  --strict  an unanswered WARN counts as FAIL (exit 1)
Tags: [FAIL] the output does not give the answer (exit 1); [WARN] a mismatch with the request, or no provenance;
[INFO] answered items and notes; [SKIP] nothing to check (no answer.json). Exit 1 only on FAIL.
Python:
  import provenance as P;  res = P.check(ws);  print(res["text"]);  res["items"]   # [{tag, aspect, key, message}]
"""
from __future__ import annotations

import argparse
import ast
import json
import math
import operator
import re
import sys
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))
import answer as A  # noqa: E402
import mf6_read as R  # noqa: E402
import statement_util as SU  # noqa: E402

PROV_FILE = A.PROV_FILE
POINT_FNS = ("head_at", "conc_at", "temp_at", "drawdown", "time_to")
REL_TOL = 1e-9                  # re-read value vs answer.json (plus the answer's printed digits)


# ================================================================================================ loading
def load(ws: Path, prov_file: Path | None = None):
    """(answers, provenance dict, readings log newest first). prov_file: the answer_provenance.json to use (default
    WS/answer_provenance.json; finish_gate.py also accepts one next to the answer's simulation)."""
    try:
        ans = json.loads((ws / "answer.json").read_text())
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        ans = None
    pf = Path(prov_file) if prov_file else ws / PROV_FILE
    prov = A._read_prov(pf)
    with A._quiet():
        logged = A._logged_readings(ws) if (ws / PROV_FILE).exists() or list(ws.glob(f"*/{PROV_FILE}")) else []
        if pf.parent.resolve() != ws.resolve() and pf.exists():
            ids = {r.get("id") for r in logged}
            logged += [r for r in A._logged_readings(pf.parent) if r.get("id") not in ids]
    return ans, prov, logged


# ================================================================================================ re-reading
class Unreadable(Exception):
    """The re-read cannot be done or its result cannot be interpreted (file or folder gone, no such record, time or
    field, a record the tool does not read): a WARN reread to fix or answer, never a FAIL."""


class Choices:
    """A re-read the tool cannot interpret for sure: a hand reading of a record with several value fields and no
    "part" naming one (DATA-SPDIS: qx, qy, qz; DATA-SAT: sat; every field is a candidate), or of FLOW-JA-FACE (one
    flow per cell connection; the candidate is the sum over the cell's connections, as v2.6.1 read it). The key
    passes when a candidate gives the answer; otherwise it is a WARN reread with `hint`, never a FAIL."""

    def __init__(self, options, hint=""):
        self.options = list(options)              # [(field name or None, value)]
        self.hint = hint

    def __repr__(self):
        return "one of " + ", ".join(f"{n or 'value'} {v:.10g}" for n, v in self.options)


MAX_COMBOS = 64                 # candidate combinations tried for an entry with several Choices readings
_NOT_VALUES = ("node", "node2", "q")


def _same(recorded: float, val) -> bool:
    """A recorded reading value equals the re-read (any candidate of a Choices)."""
    if isinstance(val, Choices):
        return any(same_number(float(recorded), v) for _, v in val.options)
    return same_number(float(recorded), val)


def _resolve(p, folder: Path) -> Path:
    p = Path(p)
    return p if p.is_absolute() else (folder / p)


def reread(rd: dict, folder: Path):
    """The value of one reading, read again from the output (folder: where its relative paths start): a float, or
    Choices for a record with several value fields and no "part" (DATA-SPDIS). Unreadable when it cannot be done."""
    if rd.get("fn"):
        return _reread_call(rd, folder)
    if rd.get("file"):
        return _reread_hand(rd, folder)
    raise Unreadable("the reading names neither an answer.py function (fn, args) nor a file")


def _reread_call(rd, folder):
    fn = getattr(A, str(rd["fn"]), None)
    if fn is None or not callable(fn) or rd["fn"].startswith("_"):
        raise Unreadable(f"answer.py has no function {rd['fn']!r}")
    args = dict(rd.get("args") or {})
    ws = _resolve(rd.get("ws") or ".", folder)
    # v2.7 changed two defaults; a reading recorded before them is re-read as it was made: time readers then
    # counted from t = 0 (now from the end of a leading steady period), budget left out <term>-TO-MVR
    if rd["fn"] in ("time_to", "time_to_pumped") and "time_origin" not in rd and "t_origin" not in args:
        args["t_origin"] = 0.0
    if rd["fn"] == "budget" and "include_mvr" not in rd and "include_mvr" not in args:
        args["include_mvr"] = False
    for k in ("wells",):
        if isinstance(args.get(k), list) and len(args[k]) == 1 and rd["fn"] != "pumped":
            args[k] = args[k][0]
    if isinstance(args.get("box"), list):
        args["box"] = tuple(args["box"])
    old = A._OFF[0]
    A._OFF[0] = True
    try:
        with A._quiet():
            out = fn(ws, **args)
    except Exception as e:  # noqa: BLE001
        raise Unreadable(f"{rd['fn']}() failed: {type(e).__name__}: {e}") from None
    finally:
        A._OFF[0] = old
    if rd.get("stat"):
        return float(out[rd["stat"]])
    if rd.get("element") is not None:
        return float(np.asarray(out[1], float)[int(rd["element"])])
    if isinstance(out, tuple):
        raise Unreadable(f"{rd['fn']}() returns arrays, not one value")
    return float(out)


def _times_pick(times, t, what):
    times = np.asarray(times, float)
    if t is None:
        return float(times[-1])
    j = int(np.argmin(np.abs(times - float(t))))
    if abs(times[j] - float(t)) > 1e-6 * max(1.0, abs(float(t))):
        raise Unreadable(f"{what} has no record at t = {float(t):g} (saved {times[0]:g} .. {times[-1]:g})")
    return float(times[j])


def _hand_cells(rd, g):
    cells = rd.get("cells") or ([rd["cell"]] if rd.get("cell") is not None else None)
    if cells is None and rd.get("node") is not None:
        cells = [[int(rd["node"])]]
    if cells is None:
        return None
    out = []
    for c in cells:
        c = c if isinstance(c, (list, tuple)) else [c]
        if g is None:
            if len(c) != 1:
                raise Unreadable("no grid file found to turn the cell into a node number")
            out.append(int(c[0]))
        else:
            k, i = g.from_cellid(c)
            out.append(g.node(k, i))
    return out


def _grid_for(path: Path):
    sim = SU.sim_of(path)
    if sim is None:
        return None, None, None
    own = SU.output_owner(sim, path)
    mname = own[1] if own else next((mn for mt, mn, _ in SU.models(sim) if mt == "GWF6"), None)
    return sim, mname, (SU.grid_of(sim, mname) if mname else None)


def _reread_hand(rd, folder):
    p = _resolve(rd["file"], folder)
    if not p.exists():
        raise Unreadable(f"{p} does not exist")
    var = str(rd.get("variable") or "").strip()
    t = rd.get("time")
    if p.suffix.lower() == ".csv":
        import pandas as pd
        df = pd.read_csv(p)
        cols = {c.strip().upper(): c for c in df.columns}
        if var.upper() not in cols:
            raise Unreadable(f"{p.name} has no column {var!r}")
        tc = cols.get("TIME", df.columns[0])
        tt = df[tc].to_numpy(float)
        vv = df[cols[var.upper()]].to_numpy(float)
        if t is None:
            return float(vv[-1])
        if not (tt.min() - 1e-9 <= float(t) <= tt.max() + 1e-9):
            raise Unreadable(f"t = {t} outside {p.name} ({tt.min():g} .. {tt.max():g})")
        return float(np.interp(float(t), tt, vv))
    sim, mname, g = _grid_for(p)
    # a head-type file (HEAD, CONCENTRATION, TEMPERATURE, STAGE, ...) or a budget file

    def headtype():
        import flopy
        f = flopy.utils.HeadFile(str(p), text=var.upper() or "HEAD") if var.upper() not in ("", "HEAD") \
            else flopy.utils.HeadFile(str(p))
        tu = _times_pick(f.get_times(), t, p.name)
        a = np.asarray(f.get_data(totim=tu), float).ravel()
        nodes = _hand_cells(rd, g)
        if nodes is None:
            raise Unreadable("a value of a head-type file needs cell= or node=")
        return float(np.mean([a[n - 1] for n in nodes]))
    head_err = None
    if var.upper() in ("", "HEAD", "CONCENTRATION", "TEMPERATURE", "STAGE", "DRAWDOWN", "SORBATE", "CIM",
                       "COMPACTION", "CSUB-COMPACTION", "STRT") or not var:
        try:
            return headtype()
        except Unreadable:
            raise
        except Exception as e:  # noqa: BLE001
            head_err = e
    try:
        cb = R._cbc(p)
    except Exception as e:  # noqa: BLE001
        # v2.6.3: a head-type file under another text (CSUB-ZDISPLACE, ...): the budget-file reader raised a
        # UnicodeDecodeError on it (sonnet HSP02); read it as a head-type file with that text
        try:
            return headtype()
        except Unreadable:
            raise
        except Exception:  # noqa: BLE001   (neither: an ERROR line in check(), as v2.6.2)
            raise e from None
    recs = R._cbc_records(cb, var, rd.get("package"))
    if not recs:
        raise Unreadable(f"no {var!r} record in {p.name}" + (f" ({head_err})" if head_err else ""))
    ts = sorted({r[0] for r in recs})
    tu = _times_pick(ts, t, p.name)
    part = str(rd.get("part") or "").strip()
    pl = part.lower()
    flow_part = pl in ("", "net", "in", "out")
    nodes = _hand_cells(rd, g)
    tot, named, cands, loose = 0.0, {}, {}, []

    def qsum(q):
        q = np.asarray(q, float)
        return float(q[q > 0].sum() if pl == "in" else -q[q < 0].sum() if pl == "out" else q.sum())
    for tt, _, d in recs:
        if abs(tt - tu) > 1e-9 * max(1.0, abs(tu)):
            continue
        if isinstance(d, np.ndarray) and d.dtype.names is None:            # imeth 1: one value per cell
            a = np.asarray(d, float).ravel()
            tot += qsum(a if nodes is None else a[np.asarray(nodes) - 1])
            if not flow_part:
                loose.append(f"{var} holds one value per cell, it has no field {part!r} (its value is used)")
            continue
        names = {n.lower(): n for n in d.dtype.names}
        sel = np.ones(len(d), bool) if nodes is None else np.isin(np.asarray(d["node"], int), nodes)
        extra = [names[n] for n in names if n not in _NOT_VALUES]
        if pl in names and pl not in ("node", "node2"):                      # the field named in "part"
            v = np.asarray(d[names[pl]], float)[sel]
            if pl == "q":
                tot += float(v.sum())
                continue
            if not v.size:
                raise Unreadable(f"no {var} entry in the cell(s) read")
            named.setdefault(names[pl], []).append(float(v.mean()))
            continue
        tot += qsum(np.asarray(d["q"], float)[sel])                         # the flow, as v2.6.1 read it
        if var.upper().startswith("DATA-") and extra and flow_part:          # q is a placeholder (0): every field
            for n in extra:                                                  # is a candidate (DATA-SPDIS, -SAT)
                v = np.asarray(d[n], float)[sel]
                if v.size:
                    cands.setdefault(n, []).append(float(v.mean()))
        elif not flow_part:
            loose.append(f"{var} has no field {part!r} (fields: {', '.join(extra) or 'q only'}): its flow is used")
    if named:
        return float(np.mean([x for v in named.values() for x in v]))
    if cands:
        vals = {n: float(np.mean(v)) for n, v in cands.items()}
        if len(vals) == 1:                                               # DATA-SAT: its one field
            return next(iter(vals.values()))
        return Choices(list(vals.items()) + [(None, tot)])
    if var.upper() == "FLOW-JA-FACE":
        return Choices([(None, tot)], "FLOW-JA-FACE holds one flow per cell connection; the re-read sums the "
                       "connections of the cell(s), which need not be the flow read: read a face flow or a budget "
                       "term with answer.py")
    if loose:
        return Choices([(None, tot)], "; ".join(dict.fromkeys(loose)) + ": name a field of the record in \"part\", "
                       "or net / in / out")
    return tot


# ------------------------------------------------------------------------------------------------ expressions
_OPS = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul, ast.Div: operator.truediv,
        ast.Pow: operator.pow}


def entry_expr(e: dict) -> str:
    """The expression of an entry (expr, or combine / weights with factor and offset)."""
    ids = list((e.get("readings") or {}).keys())
    if e.get("expr"):
        x = str(e["expr"])
    elif e.get("weights") is not None:
        w = list(e["weights"])
        x = " + ".join(f"{float(a)!r} * {i}" for a, i in zip(w, ids))
    elif e.get("combine"):
        c = str(e["combine"]).lower()
        if c == "mean":
            x = "(" + " + ".join(ids) + f") / {len(ids)}"
        elif c == "sum":
            x = " + ".join(ids)
        elif c in ("difference", "diff"):
            x = " - ".join(ids)
        elif c in ("max", "min"):
            x = f"{c}({', '.join(ids)})"
        else:
            raise ValueError(f"combine {c!r}: use mean, sum, difference, min, max or weights")
    elif len(ids) == 1:
        x = ids[0]
    else:
        raise ValueError("several readings without expr or combine")
    f, o = float(e.get("factor", 1.0) or 1.0), float(e.get("offset", 0.0) or 0.0)
    if f != 1.0:
        x = f"({x}) * {f!r}"
    if o != 0.0:
        x = f"({x}) + {o!r}"
    return x


def evaluate(expr: str, values: dict) -> float:
    """Arithmetic on reading ids (+ - * / **, unary -, round, abs, min, max) and numbers."""
    def ev(n):
        if isinstance(n, ast.Expression):
            return ev(n.body)
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)):
            return float(n.value)
        if isinstance(n, ast.Name):
            if n.id not in values:
                raise ValueError(f"unknown reading id {n.id!r}")
            return float(values[n.id])
        if isinstance(n, ast.BinOp) and type(n.op) in _OPS:
            return _OPS[type(n.op)](ev(n.left), ev(n.right))
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)):
            return -ev(n.operand) if isinstance(n.op, ast.USub) else ev(n.operand)
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in ("round", "abs", "min", "max"):
            a = [ev(x) for x in n.args]
            if n.func.id == "round":
                return round(a[0], int(a[1])) if len(a) > 1 else float(round(a[0]))
            return {"abs": abs, "min": min, "max": max}[n.func.id](*a)
        raise ValueError(f"not allowed in a provenance expression: {ast.dump(n)[:60]}")
    return float(ev(ast.parse(str(expr), mode="eval")))


def _no_round(expr: str) -> str:
    """The expression with every round(x, n) replaced by x (for the unit-factor test)."""
    tree = ast.parse(str(expr), mode="eval")

    class T(ast.NodeTransformer):
        def visit_Call(self, n):
            self.generic_visit(n)
            if isinstance(n.func, ast.Name) and n.func.id == "round" and n.args:
                return n.args[0]
            return n
    return ast.unparse(T().visit(tree))


def same_number(answer: float, value: float) -> bool:
    """answer equals value, or value rounded to the digits the answer is written with."""
    if abs(answer - value) <= REL_TOL * max(abs(answer), abs(value), 1e-300):
        return True
    return A._rounded(answer, value)


# ================================================================================================ the request
_NUM = r"[-+]?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?(?:[eE][-+]?\d+)?"
_TU = {"s": "s", "sec": "s", "secs": "s", "second": "s", "seconds": "s", "min": "min", "mins": "min",
       "minute": "min", "minutes": "min", "h": "h", "hr": "h", "hrs": "h", "hour": "h", "hours": "h", "d": "d",
       "day": "d", "days": "d", "week": "wk", "weeks": "wk", "wk": "wk", "month": "month", "months": "month",
       "mo": "month", "yr": "yr", "yrs": "yr", "year": "yr", "years": "yr"}
_TUR = r"(seconds?|secs?|minutes?|mins?|min|hours?|hrs?|hr|days?|weeks?|wk|months?|mo|years?|yrs?|yr|s|h|d)"
_TIME_RE = [
    re.compile(r"\bt\s*=\s*(" + _NUM + r")\s*" + _TUR + r"\b"),
    re.compile(r"(?<![\w.^/])(" + _NUM + r")\s?-?\s?" + _TUR + r"\b(?!\s*(?:/|per\b|-?\s*(?:time[- ]?)?steps?\b|"
               r"long time steps|period|average|mean|window|running|half-life|half life|cycle|of (?:pumping|injection)"
               r"))"),
    re.compile(r"\b(day|week|month|year)\s+(" + _NUM + r")\b(?!\s*(?:-|to)\s*\d)"),
]
_STEP_BEFORE = re.compile(r"(?:steps?|step length|step size|time step|increments?|intervals?|periods?|spin-?up|"
                          r"half-?life|duration|lasting|lasts|every|each|per)\s*(?:of|=|:)?\s*(?:about\s+)?$", re.I)
_REL_AFTER = re.compile(r"^\s*(?:after|since|from|following|past)\s+(?!the start|start|t\s*=\s*0|time zero|the "
                        r"beginning)", re.I)
_KEY_TIME = [re.compile(r"(?:^|_)(\d+(?:p\d+)?)(d|day|days|yr|y|years?|min|h|hr|hrs|s|wk|mo|months?)(?=_|$)"),
             re.compile(r"(?:^|_)(day|year|yr|month|hour|min|week)(\d+(?:p\d+)?)(?=_|$)")]
_COORD = {ax: re.compile(r"(?<![\w.])" + ax + r"\s*=\s*(" + _NUM + r")\s*(km|m|ft|cm)?\b") for ax in "xyz"}
_PAIR = re.compile(r"(?<![\w)])\(\s*(" + _NUM + r")\s*(?:m|ft|km)?\s*,\s*(" + _NUM + r")\s*(?:m|ft|km)?\s*\)"
                   r"(\s*(?:m|ft|km)\b)?")
_LAYER = re.compile(r"\blayers?[- ](\d+)((?:\s*(?:,|and|or|to|-|through)\s*\d+)*)", re.I)
_COLROW = {w: re.compile(r"\b" + w + r"s?\s+(\d+)\b", re.I) for w in ("column", "row")}
_ASK = re.compile(r"\b(?:report|what (?:is|are|will)|compute|calculate|determine|predict|give me|how (?:many|long|much))\b",
                  re.I)
_NAME = re.compile(r"\b([A-Z]{1,4}-?\d{1,3}[A-Za-z]?|(?:well|piezometer|borehole|point|gauge|station)\s+"
                   r"[A-Z0-9](?:[\w-]{0,4})?)\b")


def _sentences(body: str) -> list[tuple[int, int]]:
    """(start, end) of the sentences (and bullet lines) of the request."""
    out, a = [], 0
    for m in re.finditer(r"(?<!\be\.g)(?<!\bi\.e)(?<![\d.])[.!?](?=\s+(?:[A-Z(\-*]|$))|\n\s*\n|\n\s*[-*] ", body):
        out.append((a, m.end()))
        a = m.end()
    out.append((a, len(body)))
    return [(s, e) for s, e in out if body[s:e].strip()]


_DESC_AFTER = re.compile(r"\s*(?::|=|\(\s*(?!key\b)[a-z]{3,}[\s,-]|,\s*(?:the|in)\b)", re.I)


def _after_end(text: str, j: int, key: str, keys: list | None, end: int) -> int | None:
    """End of the description that follows a key mention ending at j ("KEY: the head at ...", "KEY = ...",
    "KEY (head at x = 300 m)", "KEY, the ..."): the next key mention or `end`; None for the other style."""
    if not _DESC_AFTER.match(text[j:j + 16]):
        return None
    nxt = [m.start() for k in (keys or []) if k != key for m in re.finditer(re.escape(k), text[j:end])]
    return j + min(nxt) if nxt else end


def segments(body: str, key: str, keys: list | None = None) -> tuple[str, str]:
    """(own text, window) of the request that describe `key`: own = from the previous key mention (or the
    sentence start) to this key's mention ("... at x = 750 m (key h_x750_m)"), or, when the description follows the
    key ("h_obs_m: the head at ...", "h_obs_m = ...", "h_obs_m, the head ..."), from the key to the next key
    mention or the sentence end; window = that sentence, plus the sentence before when this one only lists the
    keys ("Write answer.json with the keys ...")."""
    i = body.find(key)
    if i < 0:
        return "", ""
    sents = _sentences(body)
    si = next((n for n, (s, e) in enumerate(sents) if s <= i < e), len(sents) - 1)
    s0, e0 = sents[si]
    j = i + len(key)
    end = _after_end(body, j, key, keys, e0)
    if end is not None:
        return body[j:end], _blank_others(body[s0:e0], key, keys)
    others = [m.end() for k in (keys or []) if k != key for m in re.finditer(re.escape(k), body[s0:i])]
    a = s0 + max(others) if others else s0
    own = body[a:i]
    window = body[s0:e0]
    before = body[max(s0, i - 40):i]
    listing = bool(re.search(r"answer\.json|\bkeys\b|\bkeys?\s*:|with (?:the )?keys?\b|exactly these", body[s0:e0], re.I)) \
        and not re.search(r"\(\s*key\s*$", before, re.I) and \
        len(re.sub(r"answer\.json|with|the|keys?|and|write|report|\(.*?\)|[\w]+_[\w]+|[^\w]", " ", own).split()) < 4
    if listing and si > 0:
        ps, pe = sents[si - 1]
        window = body[ps:pe] + " " + window
        own = body[ps:pe]
    return own, _blank_others(window, key, keys)


def _blank_others(window: str, key: str, keys: list | None) -> str:
    """The window with the descriptions of the OTHER keys written after them ("KEY2: ... (x = 300 m)") blanked."""
    w = window
    for k in (keys or []):
        if k == key:
            continue
        for m in re.finditer(re.escape(k), window):
            end = _after_end(window, m.end(), k, keys, len(window))
            if end is not None:
                w = w[:m.end()] + " " * (end - m.end()) + w[end:]
    return w


def _times_in(text: str) -> list[dict]:
    out = []
    for n, rx in enumerate(_TIME_RE):
        for m in rx.finditer(text):
            if n == 2:
                u, v = _TU.get(m.group(1).lower(), m.group(1).lower()), m.group(2)
            else:
                v, u = m.group(1), _TU.get(m.group(2).lower())
            if u is None:
                continue
            before = text[max(0, m.start() - 40):m.start()]
            if n == 1 and _STEP_BEFORE.search(before):
                continue
            val = SU.num(v)
            if u == "d" and 360 <= val <= 366.5 and re.search(r"years?|yr", before[-25:] + text[m.end():m.end() + 20],
                                                              re.I):
                continue                                    # the length of the year ("years of 365.25 days")
            if n == 2 and u == "yr" and 1800 <= val <= 2200:
                continue                                    # a calendar year
            rel = bool(_REL_AFTER.match(text[m.end():m.end() + 40]))
            out.append({"value": val, "unit": u, "phrase": text[m.start():m.end()].strip(), "relative": rel})
    seen, res = set(), []
    for t in out:
        k = (t["value"], t["unit"])
        if k not in seen:
            seen.add(k)
            res.append(t)
    return res


def key_times(key: str) -> list[dict]:
    out = []
    for n, rx in enumerate(_KEY_TIME):
        for m in rx.finditer(key):
            v, u = (m.group(1), m.group(2)) if n == 0 else (m.group(2), m.group(1))
            u = _TU.get(u.lower(), {"y": "yr", "mo": "month"}.get(u.lower()))
            if u is None:
                continue
            if m.end() == len(key) and n == 0:
                continue                                    # the key's own unit (..._time_d)
            out.append({"value": SU.num(v), "unit": u, "phrase": f"key {key}", "relative": False})
    return out


def _named_points(body: str) -> dict:
    """{normalised name: (x, y)} for names given with coordinates ('MW-1 (250, 150)', 'well A at x = 150 m, y = 0')."""
    out = {}
    for m in _NAME.finditer(body):
        tail = body[m.end():m.end() + 90]
        p = _PAIR.search(tail)
        xs, ys = _COORD["x"].search(tail), _COORD["y"].search(tail)
        cut = re.search(r"[.;]\s|\band\b", tail)
        lim = cut.start() if cut else len(tail)
        pt = None
        if p and p.start() <= min(lim, 40):
            pt = (SU.num(p.group(1)), SU.num(p.group(2)))
        elif xs and ys and xs.start() <= min(lim, 40) and ys.start() <= lim + 20:
            pt = (SU.num(xs.group(1)), SU.num(ys.group(1)))
        if pt is not None:
            out.setdefault(re.sub(r"[^a-z0-9]", "", m.group(1).lower()), pt)
    return out


def targets(text: str, key: str, keys: list | None = None) -> dict:
    """What the request states for `key`: points (x, y), xs (x only), zs, layers / columns / rows (1-based),
    times [{value, unit, phrase, relative}], steady; own and window text."""
    body = SU.request_body(text)
    own, window = segments(body, key, keys)
    t = {"own": own.strip(), "window": window.strip(), "points": [], "xs": [], "ys": [], "zs": [], "layers": [],
         "columns": [], "rows": [], "times": [], "steady": False, "end": False}
    if not own and not window:
        return t
    # what is asked starts at "report" / "what is" / ...: coordinates before it describe the set-up (a boundary
    # "centred at x = 0"), not the place of the answer
    asks = list(_ASK.finditer(own))
    if asks:
        own = own[asks[-1].start():]
    asks = list(_ASK.finditer(window))
    if asks:
        window = window[asks[0].start():]

    def coords(s):
        pts = [(SU.num(m.group(1)), SU.num(m.group(2))) for m in _PAIR.finditer(s)
               if not re.search(r"(?:cells?|nodes?|row,\s*col\w*\)?|layer,\s*row\w*|\(lay\w*)\s*$",
                                s[max(0, m.start() - 24):m.start()], re.I)]
        km = lambda m: 1000.0 if m.group(2) == "km" else 1.0  # noqa: E731
        xm, ym = list(_COORD["x"].finditer(s)), list(_COORD["y"].finditer(s))
        used_x, used_y = set(), set()
        for a, mx in enumerate(xm):                         # "x = 150 m, y = 0": one point
            for b, my in enumerate(ym):
                if b not in used_y and 0 <= my.start() - mx.end() <= 25:
                    pts.append((SU.num(mx.group(1)) * km(mx), SU.num(my.group(1)) * km(my)))
                    used_x.add(a)
                    used_y.add(b)
                    break
        xs = [SU.num(m.group(1)) * km(m) for a, m in enumerate(xm) if a not in used_x]
        ys = [SU.num(m.group(1)) * km(m) for b, m in enumerate(ym) if b not in used_y]
        zs = [SU.num(m.group(1)) for m in _COORD["z"].finditer(s)]
        return pts, xs, ys, zs
    names = _named_points(body)
    named = [names[tok] for tok in key.lower().split("_") if tok in names]
    pts, xs, ys, zs = coords(own)
    if not (pts or xs or ys or zs):                         # the sentence (other keys' own descriptions blanked)
        pts, xs, ys, zs = coords(window)
    if named:                                               # the key names a well defined with its coordinates
        pts, xs, ys = named, [], []
    elif not pts and not (xs and ys):
        for m in _NAME.finditer(own or window):
            nm = re.sub(r"[^a-z0-9]", "", m.group(1).lower())
            if nm in names and names[nm] not in pts:
                pts.append(names[nm])
    t.update(points=pts, xs=xs, ys=ys, zs=zs)
    for s in (own, window):
        lay = []
        for m in _LAYER.finditer(s):
            lay.append(int(m.group(1)))
            lay += [int(x) for x in re.findall(r"\d+", m.group(2) or "")]
        if lay:
            t["layers"] = sorted(set(lay))
            break
    for w in ("column", "row"):
        for s in (own, window):
            v = [int(m.group(1)) for m in _COLROW[w].finditer(s)]
            if v:
                t[w + "s"] = sorted(set(v))
                break
    tm = key_times(key) + _times_in(own)
    if not tm:
        tm = _times_in(window)
    t["times"] = tm
    low = (own + " " + key).lower()
    t["steady"] = "steady" in low or "long-term" in low or "longterm" in low
    t["end"] = bool(re.search(r"end of the (?:simulation|run|model|period)|at the end\b", own, re.I))
    return t


# ================================================================================================ comparisons
def _point_readings(e: dict, folder: Path) -> list[dict]:
    """Readings of an entry with a location: {id, x, y, layer (1-based), grid, cell i, rd}."""
    out = []
    for rid, rd in (e.get("readings") or {}).items():
        g, x, y, lay, i = None, None, None, None, None
        try:
            if rd.get("fn") in POINT_FNS:
                ws = _resolve(rd.get("ws") or ".", folder)
                mt = (rd.get("mtype") or "GWF") + "6"
                sim, mname = A.find_sim(ws, mt if mt != "PRT6" else "GWF6", rd.get("model") or (rd.get("args") or {}).get("model"))
                g = SU.grid_of(sim, mname)
                a = rd.get("args") or {}
                x, y = a.get("x"), a.get("y")
                lay = rd.get("layer")
                if lay is None and g is not None and g.type != "DISU" and x is not None:
                    i0 = g.cell_at(x, y)
                    if a.get("z") is not None and i0 is not None:
                        ks = g.layers_holding(i0, float(a["z"]))
                        lay = ks[0] + 1 if ks else None
                    else:
                        lay = int(a.get("layer") or 0) + 1
            elif rd.get("file") and (rd.get("cell") is not None or rd.get("node") is not None):
                p = _resolve(rd["file"], folder)
                _, _, g = _grid_for(p)
                if g is None or g.type == "DISU":
                    continue
                c = rd.get("cell") if rd.get("cell") is not None else [rd["node"]]
                k, i = g.from_cellid(c)
                x, y, _ = g.centre(k, i)
                lay = k + 1
            else:
                continue
        except Exception:  # noqa: BLE001
            continue
        if g is None or g.type == "DISU" or x is None:
            continue
        i = g.cell_at(x, y)
        if i is None:
            continue
        out.append({"id": rid, "x": float(x), "y": float(y), "layer": lay, "grid": g, "i": i, "rd": rd})
    return out


def _reading_times(e: dict) -> list[tuple[str, float, dict]]:
    """(id, simulated time read, reading) of the readings that read at a time."""
    out = []
    for rid, rd in (e.get("readings") or {}).items():
        if rd.get("fn") in ("time_to", "time_to_pumped", "capture", "travel_times", "field"):
            continue
        t = rd.get("time")
        if rd.get("interval"):
            t = rd["interval"][-1]
        if t is None and rd.get("fn") == "drawdown":
            t = (rd.get("args") or {}).get("t1")
        if t is None and not rd.get("fn") and rd.get("file"):
            t = "last"
        if t is not None:
            out.append((rid, t, rd))
    return out


def _saved_times(rd, folder):
    ts = (rd.get("times_saved") or {})
    if ts.get("all"):
        return [float(x) for x in ts["all"]]
    if rd.get("file") and Path(_resolve(rd["file"], folder)).suffix.lower() not in (".csv",):
        p = _resolve(rd["file"], folder)
        var = str(rd.get("variable") or "").split()[0].upper() if rd.get("variable") else ""
        try:
            import flopy
            f = flopy.utils.HeadFile(str(p), text=var) if var and var != "HEAD" else flopy.utils.HeadFile(str(p))
            return [float(x) for x in f.get_times()]
        except Exception:  # noqa: BLE001
            try:
                return sorted({float(t) for t in R._cbc(p).get_times()})
            except Exception:  # noqa: BLE001
                return []
    return []


def package_reading(rd: dict, folder: Path) -> str:
    """The package (e.g. "LKE-1 (LKE)") whose own output file a reading by hand reads: a feature value (a lake, a
    stream reach, a well), not a cell of the grid; "" for a model output (OC: heads, concentrations, budgets)."""
    if rd.get("fn") or not rd.get("file"):
        return ""
    p = _resolve(rd["file"], folder)
    sim = SU.sim_of(p)
    own = SU.output_package(sim, p) if sim is not None else None
    if own is None or own[2] == "OC6":
        return ""
    return f"{own[3]} ({own[2][:-1]})"


_NO_SINGLE_TIME = re.compile(
    r"\b(?:max(?:imum)?|min(?:imum)?|peak|cumulative|integra\w*|time[- ]series|series|time to|first (?:time|exceed\w*|"
    r"reach\w*)|window|daily|hourly|monthly|yearly)\b"
    r"|\b(?:over|across|during|between|throughout)\s+(?:the\s+)?(?:\d+\s+)?(?:days?|hours?|years?|months?|time|run|"
    r"simulation|periods?|steps?|storm|event|record|transient)\b"
    r"|\b(?:each|every|all)\s+(?:the\s+)?(?:time\s+)?(?:steps?|days?|periods?|times?)\b", re.I)


def single_time(e: dict) -> bool:
    """A computed entry whose computation fixes one simulated time: all its readings read at the same explicit time
    and its description names no aggregation over time (max over days, a cumulative volume, a time to ...)."""
    if _NO_SINGLE_TIME.search(str(e.get("computed") or "")):
        return False
    ts = []
    for rid, rd in (e.get("readings") or {}).items():
        t = rd.get("time")
        if t is None or rd.get("interval") or rd.get("series") or rd.get("fn") in ("time_to", "time_to_pumped",
                                                                                     "pumped_series"):
            return False
        ts.append(float(t))
    return bool(ts) and max(ts) - min(ts) <= 1e-9 * max(1.0, abs(max(ts)))


def compare(key: str, e: dict, tg: dict, folder: Path, notes: list | None = None) -> list[tuple[str, str]]:
    """[(aspect, message)] where the provenance contradicts the request; notes (if given) gets what is not compared
    and why (package-level readings, computed values that fix no single time)."""
    out = []
    notes = notes if notes is not None else []
    pr = []
    for p in _point_readings(e, folder):              # a lake / reach / well value is not at a cell of the grid
        pkg = package_reading(p["rd"], folder)
        if pkg:
            notes.append(f"{p['id']} reads the output of {pkg}: a feature value, not compared with the request's "
                         "place or layer")
        else:
            pr.append(p)
    # ---- layer: a stated layer (1-based) or elevation z
    for p in pr:
        g, i, lay = p["grid"], p["i"], p["layer"]
        if lay is None:
            continue
        what = f"{p['id']} reads layer {lay} (1-based; layer index {lay - 1})"
        if tg["layers"] and g.nlay > 1 and lay not in tg["layers"]:
            off = any(lay == L + 1 for L in tg["layers"])
            out.append(("layer", f"{what}, the request says layer {', '.join(map(str, tg['layers']))}"
                        + (" -> a 0-based index used where the request counts from 1? (answer.py layer= is 0-based: "
                           f"layer={tg['layers'][0] - 1} is layer {tg['layers'][0]})" if off else "")))
        elif tg["zs"] and g.nlay > 1 and not tg["layers"]:
            ok, exp = False, set()
            for z in tg["zs"]:
                ks = set(g.layers_holding(i, z)) | set(g.layers_bracketing(i, z))
                exp |= {k + 1 for k in ks}
                ok = ok or (lay - 1) in ks
            if not ok:
                zr = ", ".join(f"layer {k}: {g.bots[k - 1, i]:g} to {g.tops[k - 1, i]:g}" for k in sorted(exp))
                out.append(("layer", f"{what}, cell {g.cellid(lay - 1, i)} from {g.bots[lay - 1, i]:g} to "
                            f"{g.tops[lay - 1, i]:g} m; the request's z = {', '.join(f'{z:g}' for z in tg['zs'])} "
                            f"lies in or next to {zr}" + (" -> one layer too deep or too shallow (0- vs 1-based?)"
                                                          if any(abs(lay - k) == 1 for k in exp) else "")))
    # ---- point
    for p in pr:
        g, i = p["grid"], p["i"]
        if tg["points"]:
            cells = [g.cell_at(x, y) for x, y in tg["points"]]
            hx, hy = g.half_widths(i)
            if i not in cells and not any(abs(p["x"] - x) <= hx + 1e-9 and abs(p["y"] - y) <= hy + 1e-9
                                          for x, y in tg["points"]):
                out.append(("point", f"{p['id']} reads at ({p['x']:g}, {p['y']:g}), cell {g.cellid(0, i)[1:]} of a "
                            f"layer; the request's point(s) {', '.join(f'({x:g}, {y:g})' for x, y in tg['points'])} "
                            "lie in another cell (model coordinates: x from the west, y from the south edge)"))
        elif tg["xs"] or tg["ys"]:
            hw = dict(zip("xy", g.half_widths(i)))
            for ax, vals, v in (("x", tg["xs"], p["x"]), ("y", tg["ys"], p["y"])):
                if vals and not any(abs(v - s) <= hw[ax] + 1e-9 for s in vals):
                    out.append(("point", f"{p['id']} reads at {ax} = {v:g}; the request says {ax} = "
                                f"{', '.join(f'{s:g}' for s in vals)} (more than half a cell away)"))
        if g.type == "DIS":
            r, c = i // g.ncol + 1, i % g.ncol + 1
            if tg["columns"] and c not in tg["columns"] and g.ncol > 1 and not tg["points"] and not tg["xs"]:
                out.append(("point", f"{p['id']} reads column {c}; the request says column "
                            f"{', '.join(map(str, tg['columns']))}"))
            if tg["rows"] and r not in tg["rows"] and g.nrow > 1 and not tg["points"] and not tg["ys"]:
                out.append(("point", f"{p['id']} reads row {r}; the request says row {', '.join(map(str, tg['rows']))}"))
    # ---- time
    rts = _reading_times(e)
    if tg["times"] and rts and e.get("computed") and not single_time(e):
        notes.append(f"computed ({str(e['computed'])[:80]}) from readings that fix no single time: its time is not "
                     "compared with the request")
        rts = []
    if tg["times"] and rts:
        for rid, t, rd in rts:
            sim = (SU.sim_of(_resolve(rd["file"], folder)) if rd.get("file") else None) \
                or SU.sim_of(_resolve(rd.get("ws") or ".", folder)) or folder
            mname = rd.get("model")
            if not mname and rd.get("file"):                  # a reading by hand: the model that writes the file
                own = SU.output_owner(sim, rd["file"])
                mname = own[1] if own else None
            # the model's TDIS TIME_UNITS (a simulation setting: also for a file no model names, e.g. a listing)
            tu = rd.get("time_unit") or (SU.model_units(sim, mname)[1] if (Path(sim) / "mfsim.nam").is_file()
                                         else "d?")
            saved = _saved_times(rd, folder)
            tval = (saved[-1] if saved else None) if t == "last" else float(t)
            if tval is None:
                continue
            starts = SU.period_starts(sim)
            t_tr = SU.first_transient_start(sim)          # a steady first period (or several): the stated span
            cands = []                                   # may be counted from the start of the transient run
            for st in tg["times"]:
                for c in SU.to_model(st["value"], st["unit"], {"d": "d", "s": "s", "min": "min", "h": "h",
                                                                "yr": "yr"}.get(str(tu).rstrip("?"), "d")):
                    cands.append((c, st))
            def hit(c, st):      # the time itself; counted from the end of a first (spin-up) period or from the
                origins = starts[1:2] if len(starts) > 2 else []        # start of the first transient period; or,
                if t_tr:                                                # stated after an event, from any period start
                    origins = origins + [t_tr]
                if st.get("relative"):
                    origins = [s0 for s0 in starts[:-1] if s0 > 0]
                return SU.close(tval, c, 2e-3) or any(SU.close(tval, s0 + c, 2e-3) for s0 in origins)
            ok = any(hit(c, st) for c, st in cands)
            if not ok:
                said = "; ".join(f"'{st['phrase']}' = {c:g} {str(tu).rstrip('?')}" for c, st in cands[:4])
                out.append(("time", f"{rid} reads t = {tval:g} {str(tu).rstrip('?')}"
                            + (f" ({rd.get('time_how')})" if rd.get("time_how") else "")
                            + f"; the request says {said}"))
            elif saved:
                c = next(c for c, st in cands if hit(c, st))
                if c > saved[-1] * (1 + 1e-6) + 1e-9:
                    out.append(("time", f"the request's time {c:g} is after the last saved output time {saved[-1]:g}"))
    # ---- unit
    ku = A._key_unit(key)
    rds = e.get("readings") or {}
    units = {r.get("unit") for r in rds.values()}
    if ku and len(units) == 1 and None not in units and "1" not in units:
        ru = str(next(iter(units)))
        want = SU.unit_factor(ru, ku)
        try:
            vals = {i: float(r.get("value")) for i, r in rds.items()}
            ex = _no_round(entry_expr(e))
            f1 = evaluate(ex, vals)
        except Exception:  # noqa: BLE001
            vals, f1 = {}, None
        if want is not None and f1 is not None and vals:
            got = None
            if len(vals) == 1:                       # the slope, so an offset (a rise above 10 m) is not a factor
                v0 = next(iter(vals.values()))
                try:
                    got = (evaluate(ex, {i: 2 * v for i, v in vals.items()}) - f1) / v0 if v0 else None
                except Exception:  # noqa: BLE001
                    got = None
            else:                    # several readings: only "no conversion at all" can be told apart
                xs = list(vals.values())
                plain = [sum(xs) / len(xs), sum(xs), xs[0] - xs[1] if len(xs) == 2 else None,
                         xs[1] - xs[0] if len(xs) == 2 else None]
                if any(p is not None and SU.close(f1, p, 1e-9) for p in plain):
                    got = 1.0
            if got is not None and not SU.close(got, want, 3e-3) and not SU.close(-got, want, 3e-3):
                out.append(("unit", f"the key asks for {ku}; the reading is in {ru} (model units) and was multiplied by "
                            f"{got:.6g}, but 1 {ru} = {want:.6g} {ku}"))
        elif want is None and ru and not ru.startswith("("):
            try:
                import units as UN
                d1, d2 = UN._parse_unit(ku)[1], UN._parse_unit(ru)[1]
                if tuple(map(float, d1)) != tuple(map(float, d2)):
                    out.append(("unit", f"the key asks for {ku} but the reading is a {ru} quantity (dimensions differ)"))
            except Exception:  # noqa: BLE001
                pass
    return out


# ================================================================================================ the check
def _entry_for(key, value, prov, logged):
    keys = prov.get("keys") if isinstance(prov.get("keys"), dict) else {}
    e = keys.get(key)
    if isinstance(e, dict) and e.get("readings"):
        return e, ""
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        m = A.match_value(float(value), logged, key)
        if m:
            expr, refs, how = m
            return {"value": value, "expr": expr, "readings": refs, "resolved": f"matched now by value: {how}",
                    "auto": True}, "matched by value against the readings log"
    return None, ""


def check(ws, request_text=None, keys=None, trace=None, prov_file=None) -> dict:
    """Run the check; returns {"text", "items", "code", "keys": {key: {...}}}. prov_file: the answer_provenance.json
    to use (default WS/answer_provenance.json); the relative paths of its readings start at its own folder."""
    ws = Path(ws).resolve()
    rep = SU.Report(f"provenance {ws}")
    ans, prov, logged = load(ws, prov_file)
    pfolder = Path(prov_file).resolve().parent if prov_file else ws
    res = {"items": rep.items, "keys": {}}
    if not isinstance(ans, dict):
        rep.add("SKIP", "no readable answer.json: nothing to check")
        res.update(text=rep.text(), code=0)
        return res
    tr, prob = (trace, "") if trace is not None else SU.read_trace(ws)
    if prob:
        rep.add("INFO", prob)
    req = request_text if request_text is not None else SU.read_request(ws)
    if req is None:
        rep.info("  request: not compared (no .request.md)")
    klist = list(keys) if keys else [k for k, v in ans.items() if isinstance(v, (int, float)) and not isinstance(v, bool)]
    for k in klist:
        v = ans.get(k)
        kr = {"value": v, "status": "", "reread": None, "flags": []}
        res["keys"][k] = kr
        if not isinstance(v, (int, float)) or isinstance(v, bool):
            kr["status"] = "not a number"
            continue

        def flag(aspect, msg, tag="WARN"):
            tk = f"provenance:{aspect}:{k}"
            a = SU.answer_for(tr, tk)
            kr["flags"].append({"aspect": aspect, "message": msg, "answered": a})
            if tag == "FAIL":
                rep.add("FAIL", f"{k}: {msg}", key=k, aspect=aspect)
            elif a:
                rep.add("INFO", f"{k}: {aspect} answered in trace.json: {a}", key=k, aspect=aspect, answer=a)
            else:
                rep.add("WARN", f"{k}: {msg} -> fix the reading, or answer in trace.json: \"{tk}\": \"<one-line "
                        "reason>\"", key=k, aspect=aspect, trace_key=tk)
        e, how = _entry_for(k, v, prov, logged)
        if e is None:
            kr["status"] = "no provenance"
            flag("missing", f"= {v!r}: no provenance (not read with answer.py, or written by hand without an entry): "
                 "describe the read with answer.note_provenance(ws, key, reads) (format in answer.py)")
            continue
        pk = prov.get("keys") if isinstance(prov.get("keys"), dict) else {}
        folder = pfolder if pk.get(k) is e else ws          # an entry matched by value has absolute paths
        vals, errs, bugs = {}, [], []
        for rid, rd in (e.get("readings") or {}).items():
            try:
                vals[rid] = reread(rd, folder)
            except Unreadable as ex:
                errs.append(f"{rid}: {ex}")
            except Exception as ex:  # noqa: BLE001   (a toolkit bug: an ERROR line, never blocking)
                bugs.append(f"{rid}: {type(ex).__name__}: {str(ex)[:160]}")
        multi = {rid: x for rid, x in vals.items() if isinstance(x, Choices)}
        fnames = sorted({n for x in multi.values() for n, _ in x.options if n})
        part_hint = "; ".join(dict.fromkeys(
            [f"name the field in the reading's \"part\" (one of {', '.join(fnames)})"] * bool(fnames)
            + [x.hint for x in multi.values() if x.hint]))
        part_hint = f"; {part_hint}" if part_hint else ""
        if bugs:
            kr["status"] = "not re-read (tool error)"
            rep.add("ERROR", f"{k}: provenance.py failed re-reading " + "; ".join(bugs)[:300] + " (a toolkit bug, "
                    "not a problem of the reading)", key=k, aspect="reread")
        elif errs:
            kr["status"] = "not re-read"
            flag("reread", "could not re-read: " + "; ".join(errs)[:300])
        elif e.get("computed"):                       # computed from the readings (a fitted peak, a search, ...)
            recd = [(rid, rd) for rid, rd in (e.get("readings") or {}).items()
                    if isinstance(rd.get("value"), (int, float))]
            stale = [rid for rid, rd in recd if not _same(rd["value"], vals[rid])]
            if stale and not any(rid in multi for rid in stale):
                kr["status"] = "differs"
                flag("reread", f"the output changed after {', '.join(stale)} was read (model rerun?): compute the "
                     "answer again from the current output", tag="FAIL")
            elif stale:
                kr["status"] = "not interpreted"
                flag("reread", f"{', '.join(stale)}: the re-read does not give the value recorded with the reading"
                     + part_hint)
            else:
                kr["status"] = "computed"
                flag("computed", f"= {v!r} is computed ({str(e['computed'])[:160]}) from {len(vals)} reading(s) that "
                     "re-read unchanged; the computation itself is not re-done")
        else:
            got, picked = None, {}
            try:
                expr = entry_expr(e)
                combos = [{}]
                for rid, x in vals.items():
                    opts = x.options if isinstance(x, Choices) else [(None, x)]
                    combos = [dict(c, **{rid: o}) for c in combos for o in opts][:MAX_COMBOS]
                for c in combos:                          # the first combination, or the first that matches
                    g = evaluate(expr, {rid: o[1] for rid, o in c.items()})
                    if got is None or same_number(float(v), g):
                        got, picked = g, c
                    if same_number(float(v), g):
                        break
            except (ValueError, ZeroDivisionError, OverflowError, TypeError, SyntaxError) as ex:
                got, expr = None, str(e.get("expr"))
                kr["status"] = "bad expression"
                flag("reread", f"the provenance expression {expr!r} cannot be evaluated ({ex})")
            if got is not None:
                kr["reread"] = got
                fld = "; ".join(f"{rid}: field {o[0]}" for rid, o in picked.items() if o[0])
                if same_number(float(v), got):
                    kr["status"] = "ok"
                    rep.info(f"  {k} = {v!r}: re-read {got:.10g} from " + "; ".join(
                        A._brief(rd) for rd in (e.get("readings") or {}).values())[:300] + (f" ({fld})" if fld else "")
                        + (f" ({how})" if how else ""))
                elif multi:
                    kr["status"] = "not interpreted"
                    flag("reread", f"answer.json holds {v!r}; the re-read of {', '.join(multi)} cannot be "
                         "interpreted for sure and gives no candidate equal to it with the provenance arithmetic ("
                         + "; ".join(f"{rid} {x!r}" for rid, x in multi.items())[:200] + ")" + part_hint)
                else:
                    kr["status"] = "differs"
                    stale = [rid for rid, rd in e["readings"].items() if isinstance(rd.get("value"), (int, float))
                             and not same_number(float(rd["value"]), vals[rid])]
                    why = (f"the output changed after {', '.join(stale)} was read (model rerun?): read it again and "
                           "update answer.json" if stale else
                           "answer.json does not hold the value read (typed by hand, or another run): write it with "
                           "write_answer from the reading")
                    flag("reread", f"answer.json holds {v!r}, but its provenance ({expr}) gives {got:.10g} from the "
                         f"output now: {why}", tag="FAIL")
        for rd in (e.get("readings") or {}).values():          # v2.7: a time counted from a steady spin-up's end
            if isinstance(rd, dict) and rd.get("time_origin"):
                rep.add("INFO", f"{k}: {rd.get('fn')} counts time from t = {rd['time_origin']:g} "
                        f"({rd.get('time_origin_how', 'origin')}), not from the model's t = 0", key=k, aspect="time origin")
        if req:
            try:
                tg = targets(req, k, klist)
                kr["request"] = {x: tg[x] for x in ("points", "xs", "ys", "zs", "layers", "columns", "rows", "times",
                                                    "steady")}
                nts = []
                for aspect, msg in compare(k, e, tg, folder, nts):
                    flag(aspect, msg)
                for n in nts:
                    rep.add("INFO", f"{k}: {n}", key=k, aspect="not compared")
            except Exception as ex:  # noqa: BLE001   (a parsing failure must not block)
                rep.add("INFO", f"{k}: request not compared ({type(ex).__name__}: {ex})")
    nf, nw = rep.count("FAIL"), rep.count("WARN")
    rep.info(f"provenance: {'FAIL' if nf else 'FLAGGED' if nw else 'OK'} ({len(klist)} keys; {nf} FAIL, {nw} WARN, "
             f"{sum(1 for x in rep.items if x['tag'] == 'INFO' and x.get('answer'))} answered)")
    res.update(text=rep.text(), code=rep.code())
    return res


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ws", type=Path)
    ap.add_argument("--keys", nargs="+")
    ap.add_argument("--request", type=Path)
    ap.add_argument("--trace", type=Path)
    ap.add_argument("--prov", type=Path)
    ap.add_argument("--strict", action="store_true", help="an unanswered WARN counts as FAIL")
    ap.add_argument("--json", type=Path)
    a = ap.parse_args(argv)
    ws = a.ws.resolve()
    req = SU.read_request(ws, a.request)
    tr = SU.read_trace(ws, a.trace)[0] if a.trace else None
    try:
        res = check(ws, req, a.keys, tr, a.prov)
    except Exception as e:  # noqa: BLE001   (a bug of this tool must not block the solver)
        print(f"provenance {ws}\n[SKIP] provenance could not finish ({type(e).__name__}: {e})")
        return 0
    text = res["text"]
    if a.strict:
        text = text.replace("\n[WARN] ", "\n[FAIL] ")
    print(text)
    if a.json:
        a.json.write_text(json.dumps({k: v for k, v in res.items() if k != "text"}, indent=1, default=str))
    if a.strict and any(x["tag"] == "WARN" for x in res["items"]):
        return 1
    return res["code"]


if __name__ == "__main__":
    sys.exit(main())
