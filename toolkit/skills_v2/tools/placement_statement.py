"""Placement statement check: is each feature the solver says it placed where its own statement (and the request)
puts it? (the solver's half of the placement check; the automatic half from the results alone is placement.py)

The solver's part is WS/placement.json, one entry per feature the request places (a well, a boundary, a river or
drain line, a source, a fault, a zone, an observation point):

  {"features": [
    {"name": "west inflow",                                 # unique; used in trace.json keys
     "request": "the west edge is held at 25.0 m and brings 3.0 mg/L nitrate",   # the request's words
     "location": {"side": "west", "layers": [1, 2]},        # one of the forms below
     "package": "CHD-1",                                    # pname (or a type, e.g. "CHD": every CHD package)
     "model": "gwf",                                        # the model holding the package (default: the GWF)
     "cells": [[1, 1, 1], [1, 2, 1]],                       # optional: the cells used, 1-based (layer, row, col);
                                                            #   DISV [layer, cell2d]; DISU [node]
     "values": {"head": 25.0, "concentration": {"nitrate": 3.0, "tracer": 0.0}},     # optional, see below
     "kper": 1}                                             # optional: stress period of the values (1-based)
  ]}

  location forms (coordinates in model units: x from the west, y from the south edge; layers 1-based):
    {"point": [x, y], "layer": 2 | "layers": [..] | "z": -15.0 | "zrange": [top, bottom]}   a well, a source cell
    {"side": "west" | "east" | "north" | "south", "layers": [..]}     the first / last active cell of each row
                                                                     (west, east) or column (north, south)
    {"line": [[x, y], ...], "layers": [..]}                           cells the polyline crosses (river, drain,
                                                                     stream); HFB: barrier faces along it
    {"polygon": [[x, y], ...], "layers": [..]}                        cells whose centre is inside (zone, lake)
    {"cells": [[l, r, c], ...]}                                       stated directly ("column 30, rows 1-20")
  values: numbers in model units, or strings with a unit ("250 gpm", "0.25 m", "3 mg/L") converted to model units;
    an elevation relative to the cell top: {"elev": {"below_top": 0.25}} (or {"below": 0.25, "land_surface": 10});
    names: the list columns (CHD head; WEL q (rate); DRN elev, cond; RIV stage, cond, rbot; GHB bhead (head), cond;
    RCH recharge; EVT surface, rate, depth; CNC conc; CTP temp; SRC smassrate; ESL senerrate; SFR rtp, rwid, rlen,
    rgrd, rbth, rhk, man; MAW scrn_top, scrn_bot; LAK belev, telev, claktype), any AUXILIARY name, and
    "concentration" / "temperature": a number, or {transport model: value}: the value that model gets at those
    cells (SSM AUX / AUXMIXED of this package, else a CNC / CTP / SRC / ESL entry of that model in the same cells;
    no source there = 0), so a source given to the wrong species model shows.

  Also read (text written instead of the forms above): "location" or "cells" as text, "rows 1-10, column 30",
    "layer 1, rows 1-10, col 30", "first column" / "last column" (row, layer), "x = 295 m", "x = 0 to 0.5 m",
    "x < 150", "cols 1-15 / cols 16-30", "all cells", "the single cell" (a one-cell grid), "(1,1,300)" (1-based;
    a tuple holding a 0 is read as 0-based flopy indices, and the line says so); a location given as {"column": 30,
    "row": 5} or {"x": 295}; "values" as text, "Q = +1.5 m3/d, T = 18.0 C", "stage 146, cond 1e4" (GHB: bhead), or
    one bare number for a package with one value column (CHD head, WEL q, RCH recharge, CNC, CTP, SRC, ESL); a
    feature named by "feature" instead of "name"; a top-level list of features; the model found by the package
    when "model" is not given (the GWF model first; the answer-source simulations first).

The tool turns each location into cells with the grid (.grb), compares them with the cells of the package (and the
stated cells), and compares the stated values with the values in the package files at those cells. [WARN] for every
mismatch, answered in WS/trace.json under "placement:<aspect>:<feature name>" (aspect: cells, values, model,
package); a value matches when equal to 1e-6 or to the precision it is stated with (the model's value rounded to
the stated digits gives the stated number, as provenance.py compares answers); a feature that cannot be read (not
an object, no package, a location or values in no readable form) is a [WARN] under "placement:unreadable:<feature
name>"; what the tool itself cannot check is an [INFO] "not checked: <reason>", never a WARN: a package type it does
not read (UZF, NPF, ZDG, PCP, arrays, ...), a "package" that is no list package of the model (an observation point,
"output", an exchange), a grid it cannot build, a value name the package has no column for; a "location" of
"perimeter" / "outer ring" / "all four sides" is the four sides; [FAIL] only when placement.json is not valid JSON
or not a list of features; [ERROR] when the tool itself fails on a feature (a toolkit bug: the feature is not checked, the line
says why, the finish gate lists it without blocking); [SKIP] without placement.json (the finish gate decides
whether it is required). Exit 1 only on FAIL.

Usage: python skills_v2/tools/placement_statement.py WS [--file placement.json] [--trace FILE] [--strict] [--json OUT]
Python: import placement_statement as PS; res = PS.check(ws); print(res["text"])
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))
import statement_util as SU  # noqa: E402
import units as UN  # noqa: E402

FILE = "placement.json"
FIXED = {"CHD6": ["head"], "WEL6": ["q"], "DRN6": ["elev", "cond"], "RIV6": ["stage", "cond", "rbot"],
         "GHB6": ["bhead", "cond"], "RCH6": ["recharge"], "EVT6": ["surface", "rate", "depth"], "CNC6": ["conc"],
         "CTP6": ["temp"], "SRC6": ["smassrate"], "ESL6": ["senerrate"]}
ALIAS = {"rate": ("q", "smassrate", "senerrate", "recharge", "rate"), "head": ("head", "bhead"),
         "elevation": ("elev",), "conductance": ("cond",), "concentration": ("conc",), "temperature": ("temp",),
         "stage": ("stage", "bhead"), "bottom": ("rbot",)}
VALUE_UNIT = {"head": "L", "bhead": "L", "stage": "L", "elev": "L", "rbot": "L", "surface": "L", "depth": "L",
              "rtp": "L", "rwid": "L", "rlen": "L", "rbth": "L", "scrn_top": "L", "scrn_bot": "L", "belev": "L",
              "telev": "L", "q": "L3/T", "rate": "L3/T", "cond": "L2/T", "recharge": "L/T", "rhk": "L/T"}


# ================================================================================================ package input
def _nd(g) -> int:
    return {"DIS": 3, "DISV": 2, "DISU": 1}[g.type]


def _to_cell(g, toks):
    """(k, i) of 1-based cellid tokens."""
    return g.from_cellid([int(t) for t in toks])


def package_entries(sim: Path, mname: str, pname: str, g, kper=None) -> tuple[str, list]:
    """(ftype, [{"cell": (k, i), "cols": {name: value}}]) of one package: list packages from the PERIOD block in effect
    in kper (1-based; None: the first PERIOD block), MAW / LAK connections, SFR reaches, HFB cell pairs."""
    pk = [(ft, p, pn) for ft, p, pn in SU.model_files(sim, mname) if pn == pname.upper()]
    if not pk:
        raise KeyError(pname)
    ft, path, pn = pk[0]
    nd = _nd(g)
    bl = SU.blocks(path)
    opts = SU.options(path)
    aux = [a.upper() for a in (opts.get("AUXILIARY") or opts.get("AUX") or [])]
    bn = "BOUNDNAMES" in opts
    out = []
    if ft in ("MAW6", "LAK6"):
        cols = ["scrn_top", "scrn_bot", "hk_skin", "radius_skin"] if ft == "MAW6" else \
            ["claktype", "bedleak", "belev", "telev", "connlen", "connwidth"]
        for name, hdr, lines in bl:
            if name == "CONNECTIONDATA":
                for l in lines:
                    t = l.split()
                    if len(t) < 2 + nd:
                        continue
                    try:
                        c = _to_cell(g, t[2:2 + nd])
                    except ValueError:
                        continue
                    out.append({"cell": c, "feature": int(t[0]), "cols": dict(zip(cols, _vals(t[2 + nd:])))})
        return ft, out
    if ft == "SFR6":
        cols = ["rlen", "rwid", "rgrd", "rtp", "rbth", "rhk", "man", "ncon", "ustrf", "ndv"]
        for name, hdr, lines in bl:
            if name == "PACKAGEDATA":
                for l in lines:
                    t = l.split()
                    if len(t) < 2 or t[1].upper() == "NONE":
                        continue
                    try:
                        c = _to_cell(g, t[1:1 + nd])
                    except ValueError:
                        continue
                    v = _vals(t[1 + nd:])
                    d = dict(zip(cols, v))
                    d.update(zip(aux, v[len(cols):]))
                    out.append({"cell": c, "feature": int(t[0]), "cols": d})
        return ft, out
    if ft == "HFB6":
        per = _period(bl, kper)
        for l in per:
            t = l.split()
            if len(t) < 2 * nd + 1:
                continue
            try:
                c1, c2 = _to_cell(g, t[:nd]), _to_cell(g, t[nd:2 * nd])
            except ValueError:
                continue
            out.append({"cell": c1, "cell2": c2, "cols": {"hydchr": _vals(t[2 * nd:2 * nd + 1])[0]}})
        return ft, out
    fixed = FIXED.get(ft)
    if fixed is None:
        raise ValueError(f"{pn} is a {ft[:-1]} package: placement_statement reads list packages (CHD, WEL, DRN, RIV, "
                         "GHB, RCH, EVT, CNC, CTP, SRC, ESL), MAW, LAK, SFR and HFB")
    if "READASARRAYS" in opts or "READARRAYGRID" in opts:
        raise ValueError(f"{pn} is read as arrays: state its cells as a polygon or cells and check the array yourself")
    for l in _period(bl, kper):
        t = l.split()
        if len(t) < nd + 1:
            continue
        try:
            c = _to_cell(g, t[:nd])
        except ValueError:
            continue
        v = _vals(t[nd:])
        d = dict(zip(fixed, v))
        d.update(zip(aux, v[len(fixed):len(fixed) + len(aux)]))
        if bn and len(v) > len(fixed) + len(aux):
            d["boundname"] = t[nd + len(fixed) + len(aux)]
        out.append({"cell": c, "cols": d})
    return ft, out


def _vals(toks):
    out = []
    for x in toks:
        try:
            out.append(float(x))
        except ValueError:
            out.append(x)
    return out


def _period(bl, kper):
    per = sorted(((int(h[0]), lines) for name, h, lines in bl if name == "PERIOD" and h and h[0].isdigit()),
                 key=lambda x: x[0])
    if not per:
        return []
    if kper is None:
        return per[0][1]
    use = [lines for k, lines in per if k <= int(kper)]
    return use[-1] if use else []


# ================================================================================================ locations
def location_cells(loc: dict, g, sim: Path) -> tuple[set, str, bool]:
    """(set of (k, i) the location gives, description, whether the layer is stated)."""
    lays = loc.get("layers") or ([loc["layer"]] if loc.get("layer") is not None else None)
    ks = [int(L) - 1 for L in lays] if lays else None
    if "cells" in loc:
        return {_to_cell(g, c if isinstance(c, (list, tuple)) else [c]) for c in loc["cells"]}, "stated cells", True
    if "point" in loc:
        x, y = (float(v) for v in loc["point"][:2])
        i = g.cell_at(x, y)
        if i is None:
            raise ValueError(f"the point ({x:g}, {y:g}) is outside the grid")
        if loc.get("z") is not None:
            ks = g.layers_holding(i, float(loc["z"]))[:1]
        elif loc.get("zrange") is not None:
            zt, zb = max(loc["zrange"]), min(loc["zrange"])
            ks = [k for k in range(g.nlay) if min(g.tops[k, i], zt) - max(g.bots[k, i], zb) > 1e-9]
        return ({(k, i) for k in ks} if ks is not None else {(k, i) for k in range(g.nlay)},
                f"point ({x:g}, {y:g})", ks is not None)
    ks2 = ks if ks is not None else list(range(g.nlay))
    if "side" in loc:
        return {(k, i) for k in ks2 for i in g.side_cells(loc["side"], k)}, f"{loc['side']} side", ks is not None
    if "line" in loc:
        from shapely.geometry import LineString
        ln = LineString([(float(a), float(b)) for a, b in loc["line"]])
        try:
            bc = g.boundary_line_cells(ln) if hasattr(g, "boundary_line_cells") else None
        except Exception:  # noqa: BLE001
            bc = None
        if bc:                     # v2.6.3: a line on the domain outline stands for the boundary cells along it
            BOUNDARY_LINES[id(loc)] = ln
            return ({(k, i) for k in ks2 for i in bc}, f"line of {len(loc['line'])} points on the domain boundary",
                    ks is not None)
        cs = g.cells_on_line(loc["line"])
        return {(k, i) for k in ks2 for i in cs}, f"line of {len(loc['line'])} points", ks is not None
    if "polygon" in loc:
        cs = g.cells_in_polygon(loc["polygon"])
        return {(k, i) for k in ks2 for i in cs}, f"polygon of {len(loc['polygon'])} points", ks is not None
    raise ValueError("location needs point, side, line, polygon or cells")


# ================================================================================================ values
YEAR_DAYS = [365.25]            # the request's year length (check() sets it; v2.6.3: "use 365 days per year")
BOUNDARY_LINES = {}             # id(location) -> the line, for a line on the domain outline (location_cells)


def _expected(name, spec, cell, g, lu, tu):
    """The stated value at a cell in model units (None: not a number)."""
    if isinstance(spec, dict) and ("below_top" in spec or "below" in spec or "above_bottom" in spec):
        k, i = cell
        if "below_top" in spec:
            return float(g.tops[k, i]) - float(spec["below_top"])
        if "above_bottom" in spec:
            return float(g.bots[k, i]) + float(spec["above_bottom"])
        return float(spec.get("land_surface", g.tops[0, i])) - float(spec["below"])
    if isinstance(spec, (int, float)) and not isinstance(spec, bool):
        return float(spec)
    if isinstance(spec, str):
        v, u = UN.parse_quantity(spec)
        dim = VALUE_UNIT.get(name)
        if not u or dim is None:
            return float(v)
        target = dim.replace("L", lu).replace("T", tu)
        target = {f"{lu}3/{tu}": f"{lu}3/{tu}", f"{lu}2/{tu}": f"{lu}2/{tu}"}.get(target, target)
        return float(UN.convert(spec, target, year_days=YEAR_DAYS[0]))
    return None


def _column(cols: dict, name: str):
    n = name.lower()
    for c in (n,) + ALIAS.get(n, ()):
        for k, v in cols.items():
            if k.lower() == c:
                return v
    return None


def _ssm_value(sim, tname, flow_pname, cells, g, kind):
    """{cell: value} that transport model tname gets at the cells of flow package flow_pname, and how."""
    files = SU.model_files(sim, tname)
    ssm = next((p for ft, p, pn in files if ft == "SSM6"), None)
    out, how = {}, ""
    if ssm is not None:
        for name, hdr, lines in SU.blocks(ssm):
            if name != "SOURCES":
                continue
            for l in lines:
                t = l.split()
                if len(t) >= 3 and t[0].upper() == flow_pname.upper() and t[1].upper() in ("AUX", "AUXMIXED"):
                    gw = next((mn for mt, mn, _ in SU.models(sim) if mt == "GWF6"), None)
                    _, ents = package_entries(sim, gw, flow_pname, g)
                    for e in ents:
                        if e["cell"] in cells:
                            v = _column(e["cols"], t[2])
                            if v is not None:
                                out[e["cell"]] = v
                    how = f"SSM {t[1].upper()} {t[2]} of {flow_pname}"
    want = {"conc": ("CNC6", "SRC6"), "temp": ("CTP6", "ESL6")}[kind]
    for ft, p, pn in files:
        if ft in want:
            try:
                _, ents = package_entries(sim, tname, pn, g)
            except (KeyError, ValueError):
                continue
            for e in ents:
                if e["cell"] in cells:
                    v = next(iter(e["cols"].values()))
                    out.setdefault(e["cell"], v)
                    how = (how + "; " if how else "") + f"{ft[:-1]} {pn}"
    for c in cells:
        out.setdefault(c, 0.0)
    return out, how or "no source of this package in that model (0)"


# ================================================================================================ the check
def _grid_of(sim, mname):
    g = SU.grid_of(sim, mname)
    if g is None:
        raise FileNotFoundError(f"no grid of model {mname}: no .grb (run the model once) and no DIS / DISV input")
    return g


def _pick_sim(ws: Path, model: str | None, sims=None, package: str | None = None):
    """(simulation, model name) a feature refers to: the answer sources (sims) first, then every simulation below
    ws. model: a model name (or a model type, "gwf", "GWT6"); without it the GWF model, or, when the GWF model has no
    such package, the model that holds it."""
    cands = [Path(s) for s in (sims or [])]
    cands += [s for s in SU.find_sims(ws) if s not in cands]
    models = [(s, mt, mn, pk) for s in cands for mt, mn, pk in SU.models(s)]
    if model:
        m = str(model).upper()
        for s, mt, mn, _ in models:
            if mn.upper() == m:
                return s, mn
        for s, mt, mn, _ in models:
            if mt in (m, m + "6"):
                return s, mn
        raise FileNotFoundError(f"no model {model} below {ws}")
    gw = [(s, mn, pk) for s, mt, mn, pk in models if mt == "GWF6"]
    p = str(package or "").upper()

    def holds(pk):
        return bool(p) and any(pn.upper() == p or ft.upper() in (p, p + "6") for ft, fn, pn in pk)
    if p and not (gw and holds(gw[0][2])):
        has = [(s, mn) for s, mt, mn, pk in models if holds(pk)]
        if has:                                            # the model holding it, in the GWF's simulation first
            same = [x for x in has if gw and x[0] == gw[0][0]] or has
            return same[0]
    if gw:
        return gw[0][0], gw[0][1]
    raise FileNotFoundError(f"no GWF model below {ws}")


# ================================================================================================ text forms
# Statements written as text instead of the structured forms: "x = 0 to 0.5 m, first column", "rows 1-10, col 30",
# "(1,1,300) 1-based", "(0,0,299)" (0-based: read as such and said so), "layer 1, rows 1-10, col 30", "cols 1-15 /
# cols 16-30", "all cells", "the single cell"; values "Q = +1.5 m3/d, T = 18.0 C", "stage 146, cond 1e4", "10.0".
_RANGE = r"(\d+)(?:\s*(?:-|to|through|–)\s*(\d+))?((?:\s*(?:,|and|&)\s*\d+(?:\s*-\s*\d+)?)*)"
_TXT_DIM = {
    "layer": re.compile(r"\blay(?:ers?)?\s+" + _RANGE, re.I),
    "row": re.compile(r"\brows?\s+" + _RANGE, re.I),
    "col": re.compile(r"\b(?:columns?|cols?)\s+" + _RANGE, re.I),
}
_TXT_END = {"layer": (r"\b(?:first|top|upper(?:most)?)\s+layer\b", r"\b(?:last|bottom|lowest|lower(?:most)?)\s+layer\b"),
            "row": (r"\b(?:first|north(?:ern)?(?:most)?|top)\s+row\b", r"\b(?:last|south(?:ern)?(?:most)?|bottom)\s+row\b"),
            "col": (r"\b(?:first|west(?:ern)?(?:most)?|left(?:most)?)\s+col(?:umn)?\b",
                    r"\b(?:last|east(?:ern)?(?:most)?|right(?:most)?)\s+col(?:umn)?\b")}
_TXT_NUM = r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?"


def _ints(m) -> list[int]:
    a = int(m.group(1))
    out = list(range(a, int(m.group(2)) + 1)) if m.group(2) else [a]
    for part in re.findall(r"\d+(?:\s*-\s*\d+)?", m.group(3) or ""):
        x = [int(v) for v in re.findall(r"\d+", part)]
        out += list(range(x[0], x[1] + 1)) if len(x) == 2 else x
    return out


def _axis(g, axis: str, seg: str):
    """1-based columns (x) or rows (y) a coordinate statement of seg gives ("x = 295", "x = 0 to 0.5", "x < 150"),
    or None."""
    if g.type != "DIS":
        return None
    if axis == "x":
        cen = [float(g.xc[c]) for c in range(g.ncol)]
        hw = [g.half_widths(c)[0] for c in range(g.ncol)]
    else:
        cen = [float(g.yc[r * g.ncol]) for r in range(g.nrow)]
        hw = [g.half_widths(r * g.ncol)[1] for r in range(g.nrow)]
    m = re.search(r"(?<![\w.])" + axis + r"\s*(<=?|>=?|=)\s*(" + _TXT_NUM + r")\s*(?:m\b)?(?:\s*(?:to|-|–)\s*(" + _TXT_NUM
                  + r"))?", seg, re.I)
    if not m:
        return None
    op, a = m.group(1), float(m.group(2))
    if op.startswith("<"):
        return [j + 1 for j, c in enumerate(cen) if c < a] or None
    if op.startswith(">"):
        return [j + 1 for j, c in enumerate(cen) if c > a] or None
    if m.group(3) is not None:
        lo, hi = sorted((a, float(m.group(3))))
        out = [j + 1 for j, c in enumerate(cen) if lo - 1e-9 <= c <= hi + 1e-9] or \
              [j + 1 for j, c in enumerate(cen) if c - hw[j] < hi - 1e-9 and c + hw[j] > lo + 1e-9]
        return out or None
    out = [j + 1 for j, c in enumerate(cen) if abs(a - c) <= hw[j] + 1e-9 * max(1.0, abs(a))]
    if len(out) > 1:                                       # on a cell face: both cells (or the edge cell)
        return out
    return out or None


def text_cells(text: str, g) -> tuple[set | None, str, bool]:
    """(cells {(k, i)} or None if unreadable, description, layer stated) of a location or a cell list written as
    text. Layers not stated: every layer (compared by plane, as a structured location without layers)."""
    s = str(text)
    low = s.lower()
    nd = _nd(g)
    tuples = [tuple(int(x) for x in t.split(",")) for t in re.findall(r"[(\[]\s*(\d+(?:\s*,\s*\d+)*)\s*[)\]]", s)]
    tuples = [t for t in tuples if len(t) == nd]
    if tuples:
        zero = ("0-based" in low or "zero-based" in low) or ("1-based" not in low and any(0 in t for t in tuples))
        cells = {_to_cell(g, [v + 1 for v in t] if zero else list(t)) for t in tuples}
        return cells, ("stated cells, read as 0-based indices" if zero else "stated cells"), True
    if re.search(r"\b(?:perimeter|outer ring|outer boundary|outer edges?|all (?:four )?(?:sides|edges)|all edge cells|"
                 r"every (?:side|edge)|"
                 r"(?:grid|domain|model) boundary)\b", low):
        lay = _TXT_DIM["layer"].search(s)
        ks = [x - 1 for x in _ints(lay)] if lay else list(range(g.nlay))
        return ({(k, i) for k in ks for sd in ("west", "east", "north", "south") for i in g.side_cells(sd, k)},
                "the perimeter (all four sides)", bool(lay))
    if re.search(r"\b(?:all|every|whole|entire)\b[^,;]{0,20}\b(?:cells?|grid|model|domain|slope)\b|^\s*all\s+\d+\s*$|"
                 r"\ball\s+\d+\b", low):
        k_all = [k for k in range(g.nlay)]
        lay = _TXT_DIM["layer"].search(s)
        ks = [x - 1 for x in _ints(lay)] if lay else k_all
        return {(k, i) for k in ks for i in range(g.ncpl) if g.idomain[k, i] > 0}, "all cells", bool(lay)
    if re.search(r"\b(?:the\s+)?(?:single|one|only)\s+cell\b", low):
        if g.nlay * g.ncpl == 1:
            return {(0, 0)}, "the single cell", True
        return None, "", False
    out, layered, desc = set(), False, []
    for seg in re.split(r"\s/\s|;|\|", s):
        dims = {}
        for d, rx in _TXT_DIM.items():
            m = rx.search(seg)
            if m:
                dims[d] = _ints(m)
        for d, (first, last) in _TXT_END.items():
            if d not in dims:
                if re.search(first, seg, re.I):
                    dims[d] = [1]
                elif re.search(last, seg, re.I):
                    dims[d] = [{"layer": g.nlay, "row": g.nrow, "col": g.ncol}[d]]
        if "col" not in dims and g.type == "DIS":
            v = _axis(g, "x", seg)
            if v:
                dims["col"] = v
        if "row" not in dims and g.type == "DIS":
            v = _axis(g, "y", seg)
            if v:
                dims["row"] = v
        if not dims:
            continue
        if g.type == "DIS":
            if not ({"row", "col"} & set(dims)) and not re.search(r"\ball\b", seg, re.I):
                continue                                  # a layer alone does not place a feature
            rows = dims.get("row") or list(range(1, g.nrow + 1))
            cols = dims.get("col") or list(range(1, g.ncol + 1))
            if any(not 1 <= r <= g.nrow for r in rows) or any(not 1 <= c <= g.ncol for c in cols):
                raise ValueError(f"'{seg.strip()}' lies outside the {g.nrow} x {g.ncol} grid")
            plane = [(r - 1) * g.ncol + c - 1 for r in rows for c in cols]
        else:
            continue
        ks = [k - 1 for k in dims["layer"]] if "layer" in dims else list(range(g.nlay))
        if any(not 0 <= k < g.nlay for k in ks):
            raise ValueError(f"'{seg.strip()}' names a layer outside 1..{g.nlay}")
        layered = layered or "layer" in dims
        out |= {(k, i) for k in ks for i in plane}
        desc.append(" ".join(seg.split()))
    if not out:
        return None, "", False
    return out, "stated as text: " + " / ".join(desc)[:80], layered


_VNAMES = {"q": "q", "rate": "q", "flow": "q", "pumping": "q", "discharge": "q", "h": "head", "head": "head",
           "chd": "head", "stage": "stage", "cond": "cond", "conductance": "cond", "elev": "elev",
           "elevation": "elev", "t": "temperature", "temp": "temperature", "temperature": "temperature",
           "conc": "concentration", "concentration": "concentration", "recharge": "recharge", "rch": "recharge",
           "rbot": "rbot", "bottom": "rbot", "surface": "surface", "depth": "depth"}
_MAIN = {"CHD6": "head", "WEL6": "q", "RCH6": "recharge", "CNC6": "conc", "CTP6": "temp", "SRC6": "smassrate",
         "ESL6": "senerrate"}


def text_values(text: str, ftype: str) -> tuple[dict, str]:
    """({name: number or "number unit"}, problem or "") of values written as text: "Q = +1.5 m3/d, T = 18.0 C",
    "stage 146, cond 1e4", "h = 10.0 m"; a bare number is the package's one value column (CHD head, WEL q, ...)."""
    s = str(text)
    out = {}
    for m in re.finditer(r"(?<![\w.])([A-Za-z][A-Za-z_]*)\s*(?:=|:)?\s*(" + _TXT_NUM + r")(?![\w.])\s*"
                         r"((?:US\s+)?[A-Za-z°µ][\w°µ^]*(?:\s?/\s?[\w^]+)?)?", s):
        name = _VNAMES.get(m.group(1).lower(), m.group(1).lower())
        if name in out:
            continue
        num, unit = m.group(2), (m.group(3) or "").strip()
        val = float(num)
        if unit and unit.lower() not in ("via", "and", "or", "in", "at", "for", "from", "to", "with", "per"):
            try:
                UN.parse_quantity(f"{num} {unit}")
                out[name] = f"{num} {unit}"
                continue
            except Exception:  # noqa: BLE001
                pass
        out[name] = val
    if out:
        return out, ""
    nums = re.findall(r"(?<![\w.])" + _TXT_NUM + r"(?![\w.])", s)
    if len(nums) == 1 and ftype in _MAIN:
        rest = s.replace(nums[0], " ", 1).strip()
        try:
            UN.parse_quantity(f"{nums[0]} {rest}") if rest else None
            return {_MAIN[ftype]: f"{nums[0]} {rest}" if rest else float(nums[0])}, ""
        except Exception:  # noqa: BLE001
            return {_MAIN[ftype]: float(nums[0])}, ""
    return {}, (f"the values {s[:80]!r} cannot be read: give {{\"<column>\": <number or \"number unit\">}} (columns "
                f"of {ftype[:-1] if ftype else 'the package'}: {', '.join(FIXED.get(ftype, ['see the docstring']))})")


def _fmt(cells, g, n=4):
    cs = sorted(cells)
    return ", ".join(str(g.cellid(k, i)) for k, i in cs[:n]) + (f" ... ({len(cs)})" if len(cs) > n else "")


def _hfb_check(f, ents, g, exp_layers, rep_flag):
    """A barrier stated as a line: every barrier face near the line, and the line covered without gaps."""
    from shapely.geometry import LineString, Point
    ln = LineString([(float(a), float(b)) for a, b in f["location"]["line"]])
    if not ents:
        rep_flag("cells", "the HFB package holds no barrier")
        return
    far, proj = [], []
    for e in ents:
        (k1, i1), (k2, i2) = e["cell"], e["cell2"]
        if exp_layers is not None and k1 not in exp_layers:
            continue
        mx, my = 0.5 * (g.xc[i1] + g.xc[i2]), 0.5 * (g.yc[i1] + g.yc[i2])
        h = max(g.size(i1), g.size(i2))
        d = ln.distance(Point(mx, my))
        if d > 0.75 * h + 1e-9:
            far.append((g.cellid(k1, i1), g.cellid(k2, i2), d))
        proj.append((ln.project(Point(mx, my)), h))
    if far:
        rep_flag("cells", f"{len(far)} barrier face(s) lie farther than 3/4 of a cell from the stated line, e.g. "
                 f"{far[0][0]}-{far[0][1]} at {far[0][2]:.3g}")
    if proj:
        proj.sort()
        h = max(p[1] for p in proj)
        gaps = [(a[0], b[0]) for a, b in zip(proj, proj[1:]) if b[0] - a[0] > 2.0 * h]
        if proj[0][0] > 1.5 * h:
            gaps.insert(0, (0.0, proj[0][0]))
        if ln.length - proj[-1][0] > 1.5 * h:
            gaps.append((proj[-1][0], ln.length))
        if gaps:
            rep_flag("cells", f"the barrier leaves {len(gaps)} gap(s) along the stated line, e.g. from "
                     f"{gaps[0][0]:.4g} to {gaps[0][1]:.4g} along it")


_FORM_ERRORS = (ValueError, KeyError, TypeError, AttributeError, IndexError)
READABLE = re.compile(r"^(?:CHD|WEL|DRN|RIV|GHB|RCH|EVT|CNC|CTP|SRC|ESL|MAW|LAK|SFR|HFB)(?:6|[-_ ]?[\w.]*)?$", re.I)


class NotChecked(Exception):
    """The tool cannot check this feature (a package type it does not read, no package at all, a grid it cannot
    build): an INFO line, never a WARN (a limit of the tool is not the solver's mistake)."""


def _not_checked(rep, name, why):
    rep.add("INFO", f"{name}: not checked: {why}", key=name, aspect="not checked")


_SNUM_RE = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def _stated_digits(spec) -> tuple[float, int, int] | None:
    """(number, decimals, exponent) of a stated value as written: 25 -> (25, 0, 0), -27.255 -> (-27.255, 3, 0),
    "2.5e-4 m/d" -> (2.5e-4, 1, -4); None for a value that is not a plain number."""
    if isinstance(spec, bool):
        return None
    if isinstance(spec, int):
        return float(spec), 0, 0
    txt = repr(float(spec)) if isinstance(spec, float) else str(spec) if isinstance(spec, str) else None
    m = _SNUM_RE.search(txt or "")
    if not m:
        return None
    t = m.group(0).lower()
    mant, _, ex = t.partition("e")
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return float(t), dec, int(ex) if ex else 0


def _rounded_match(spec, want, got) -> bool:
    """The model's value equals the stated one to the precision it was stated with: the model value (in the
    stated unit) rounded to the stated digits gives the stated number, the rule provenance.py applies to answers
    (answer._rounded: half a unit of the last digit, and the stated value keeps at least 3 significant digits)."""
    sd = _stated_digits(spec)
    if sd is None or want is None or not isinstance(got, float):
        return False
    v, dec, ex = sd
    if want == 0.0 or v == 0.0:
        return False
    r = got * v / want                                    # the model's value in the stated unit
    tol = 0.5 * 10.0 ** (ex - dec) * (1 + 1e-9)
    return abs(v - r) <= tol and tol <= 5e-3 * abs(v)


def _norm_location(loc, cells) -> tuple[dict | None, str, bool]:
    """(a structured location, why not, whether it was taken from "cells") from the stated location: a dict as
    documented (also {"column": n, "row": ..., "layer": ...} or {"x": ...}), a text, a list of cells; without a
    usable location, the stated cells."""
    if isinstance(loc, dict):
        if isinstance(loc.get("cells"), str):
            return dict({k: v for k, v in loc.items() if k != "cells"}, text=loc["cells"]), "", False
        if any(k in loc for k in ("cells", "point", "side", "line", "polygon")):
            return loc, "", False
        txt = ", ".join(f"{k} {v}" if k not in ("x", "y") else f"{k} = {v}" for k, v in loc.items()
                        if isinstance(v, (int, float, str)) and not isinstance(v, bool))
        if txt:
            return {"text": txt}, "", False
        return None, f"the location {json.dumps(loc)[:80]} names none of point, side, line, polygon, cells", False
    if isinstance(loc, str) and loc.strip():
        return {"text": loc}, "", False
    if isinstance(loc, list) and loc and all(isinstance(c, (list, tuple)) for c in loc):
        return {"cells": loc}, "", False
    if cells:                                               # no usable location: the stated cells place it
        return ({"cells": cells} if isinstance(cells, list) else {"text": str(cells)}), "", True
    return None, "no \"location\" (and no \"cells\") is given", False


def _loc_cells(loc: dict, g, sim) -> tuple[set, str, bool]:
    if "text" in loc:
        cells, desc, layered = text_cells(loc["text"], g)
        if cells is None:
            raise ValueError(f"the location {loc['text'][:80]!r} cannot be read as cells (forms: point, side, line, "
                             "polygon, cells; or text such as \"rows 1-10, column 30\", \"(1,1,300)\", \"x = 295 m\")")
        return cells, desc, layered
    return location_cells(loc, g, sim)


def _stated_cells(stated, g) -> tuple[set, bool, str]:
    """(cells, layer stated, description) of the "cells" entry: a list of 1-based cell ids, or a text."""
    if isinstance(stated, str):
        cells, desc, layered = text_cells(stated, g)
        if cells is None:
            raise ValueError(f"{stated[:80]!r} names no cells")
        return cells, layered, desc
    if not isinstance(stated, (list, tuple)):
        raise ValueError(f"{json.dumps(stated)[:60]} is not a list of cells")
    return {_to_cell(g, c if isinstance(c, (list, tuple)) else [c]) for c in stated}, True, "stated cells"


def unfilled(f: dict) -> bool:
    """A placement.json entry as answer.py's template writes it: no location (or cells) and no package."""
    def empty(v):
        return v is None or (isinstance(v, (str, list, dict, tuple)) and not (v.strip() if isinstance(v, str) else v))
    return empty(f.get("location")) and empty(f.get("cells")) and empty(f.get("package"))


def check(ws, file=None, trace=None, sims=None) -> dict:
    """Run the check; returns {"text", "items", "code", "features"}. sims: the answer-source simulations (the
    features' model is looked for there first; finish_gate.py passes them)."""
    ws = Path(ws).resolve()
    rep = SU.Report(f"placement_statement {ws}")
    res = {"items": rep.items, "features": {}}
    pf = Path(file) if file else ws / FILE
    if not pf.exists():
        rep.add("SKIP", f"no {pf.name}: nothing stated to check")
        res.update(text=rep.text(), code=0)
        return res
    try:
        data = json.loads(pf.read_text())
    except (OSError, json.JSONDecodeError, UnicodeDecodeError) as e:
        rep.add("FAIL", f"{pf.name} is not valid JSON ({e}): write it with json.dump")
        res.update(text=rep.text(), code=1)
        return res
    feats = data.get("features") if isinstance(data, dict) else data
    if feats is None and isinstance(data, dict) and data and all(isinstance(v, dict) for v in data.values()):
        feats = [dict(v, name=v.get("name") or k) for k, v in data.items()]       # {"<name>": {feature}, ...}
    if not isinstance(feats, list):
        rep.add("FAIL", f"{pf.name}: expected {{\"features\": [ ... ]}}")
        res.update(text=rep.text(), code=1)
        return res
    tr = trace if trace is not None else SU.read_trace(ws)[0]
    try:
        YEAR_DAYS[0] = SU.year_days(SU.read_request(ws)) or 365.25
    except Exception:  # noqa: BLE001
        YEAR_DAYS[0] = 365.25
    by_pkg = {}
    for f in feats:
        if isinstance(f, dict) and f.get("package"):
            by_pkg.setdefault((str(f.get("model") or "").upper(), str(f["package"]).upper()), []).append(f)
    res["unfilled"] = []
    for n, f in enumerate(feats):
        nm = (f.get("name") or f.get("feature") or f.get("id")) if isinstance(f, dict) else None
        name = str(nm) if nm not in (None, "") else f"feature {n + 1}"
        if isinstance(f, dict) and unfilled(f):
            # v2.7: an entry of answer.py's template left as written (no location, no package): a missing statement
            res["unfilled"].append(name)
            rep.info(f"  {name}: template entry not filled (no location, no package)")
            continue
        fr = {"flags": []}
        res["features"][name] = fr

        def flag(aspect, msg, name=name, fr=fr):
            tk = f"placement:{aspect}:{name}"
            a = SU.answer_for(tr, tk)
            fr["flags"].append({"aspect": aspect, "message": msg, "answered": a})
            if a:
                rep.add("INFO", f"{name}: {aspect} answered in trace.json: {a}", key=name, aspect=aspect, answer=a)
            else:
                rep.add("WARN", f"{name}: {msg} -> fix the model or the statement, or answer in trace.json: \"{tk}\": "
                        "\"<one-line reason>\"", key=name, aspect=aspect, trace_key=tk)
        try:
            _feature(f, n, name, ws, rep, flag, fr, by_pkg, sims)
        except Exception as e:  # noqa: BLE001   (a bug of this tool: reported, never counted against the statement)
            import traceback
            tb = traceback.extract_tb(e.__traceback__)[-1]
            rep.add("ERROR", f"{name}: placement_statement.py failed on this feature ({type(e).__name__}: "
                    f"{str(e)[:160]} at {Path(tb.filename).name}:{tb.lineno}): a toolkit bug, not a problem of the "
                    "statement (not checked, not blocking)", key=name, aspect="error")
    nf, nw = rep.count("FAIL"), rep.count("WARN")
    ne = rep.count("ERROR")
    rep.info(f"placement_statement: {'FAIL' if nf else 'FLAGGED' if nw else 'OK'} ({len(feats)} features; {nf} FAIL, "
             f"{nw} WARN, {sum(1 for x in rep.items if x.get('answer'))} answered"
             + (f", {ne} not checked: toolkit error" if ne else "") + ")")
    res.update(text=rep.text(), code=rep.code())
    return res


def _feature(f, n, name, ws, rep, flag, fr, by_pkg, sims):
    """Check one feature of placement.json (results through rep / flag / fr)."""
    def unreadable(msg):
        flag("unreadable", msg + " (format: placement_statement.py docstring)")
    if not isinstance(f, dict):
        unreadable(f"feature {n + 1} is a {type(f).__name__}, not an object {{\"name\", \"location\", \"package\", "
                   "...}")
        return
    if not f.get("package") or not isinstance(f.get("package"), str):
        unreadable("no \"package\" (the package name, e.g. \"WEL-1\", or its type, e.g. \"WEL\")")
        return
    try:
        sim, mname = _pick_sim(ws, f.get("model"), sims, f.get("package"))
    except FileNotFoundError as e:
        flag("model", str(e))
        return
    try:
        g = _grid_of(sim, mname)
    except FileNotFoundError as e:                         # a grid the tool cannot build (DIS2D, DISV1D, ...)
        _not_checked(rep, name, str(e))
        return
    lu, tu = (u.rstrip("?") for u in SU.model_units(sim, mname))
    ptype = str(f["package"]).upper()
    files = SU.model_files(sim, mname)
    pnames = [pn for ft, p, pn in files if pn == ptype] or [pn for ft, p, pn in files if ft == ptype + "6"
                                                             or ft == ptype]
    if not pnames:
        have = ', '.join(pn for ft, p, pn in files if ft not in ('DIS6', 'DISV6', 'DISU6', 'IC6', 'OC6', 'NPF6'))
        if READABLE.match(str(f["package"]).strip()):          # a package of a kind the tool reads: missing
            flag("package", f"model {mname} has no package {f['package']} (it has {have})")
        else:                                                  # an observation point, an exchange, no package
            _not_checked(rep, name, f"{f['package']!r} is not a package the tool reads in model {mname} (it has "
                         f"{have}): an output location or a feature without a list package")
        return
    ents, ftype = [], ""
    try:
        for pn in pnames:
            ftype, e = package_entries(sim, mname, pn, g, f.get("kper"))
            for x in e:
                x["pname"] = pn
            ents += e
    except ValueError as e:                                # UZF, NPF, ZDG, PCP, arrays: the tool does not read them
        _not_checked(rep, name, str(e))
        return
    loc, why, from_cells = _norm_location(f.get("location"), f.get("cells"))
    if loc is None:
        unreadable(why)
        return
    try:
        exp, desc, layered = _loc_cells(loc, g, sim)
    except _FORM_ERRORS as e:
        try:                                               # a location in words ("downstream end"): its stated
            if from_cells or not f.get("cells"):            # cells, when they can be read, place the feature
                raise ValueError
            exp, layered, desc = _stated_cells(f["cells"], g)
            desc = f"stated cells (the location {str(f.get('location'))[:40]!r} is not read)" + (
                "; read as 0-based (flopy) indices" if "0-based" in desc else "")
            from_cells = True
        except _FORM_ERRORS:
            unreadable(f"the location cannot be read ({e})")
            return
    fr.update(expected=sorted(g.cellid(k, i) for k, i in exp), package=pnames, ftype=ftype)
    if ftype == "HFB6":
        if "line" in loc:
            _hfb_check(dict(f, location=loc), ents, g, {k for k, _ in exp} if layered else None, flag)
            if not fr["flags"]:
                rep.info(f"  {name}: {len(ents)} barrier face(s) of {'/'.join(pnames)} lie along the stated {desc}"
                         " without gaps")
        else:
            flag("cells", "an HFB feature is checked against a \"line\" location")
        return
    pc = {x["cell"] for x in ents}
    planes = {i for _, i in pc}
    bline = BOUNDARY_LINES.get(id(loc))
    if layered:
        missing = exp - pc
    else:
        missing = {(k, i) for k, i in exp if i not in planes}
        missing = {(0, i) for _, i in missing}
    if bline is not None:
        # v2.6.3: a line on the domain outline (a shoreline the grid follows): the package must cover the line with
        # boundary cells, not hold every cell the line clips; judged by the line's stretches with no package cell
        # within half a cell, and by package cells off the line (below)
        missing = set()
        gaps, glen = g.line_gaps(bline, sorted(planes))
        if gaps:
            flag("cells", f"the stated {desc} has {gaps} stretch(es), {glen:.4g} in all, with no "
                 f"{'/'.join(pnames)} cell within half a cell")
    if missing:
        flag("cells", f"{len(missing)} of {len({i for _, i in exp}) if not layered else len(exp)} cell(s) of the "
             f"stated {desc} are not in {'/'.join(pnames)}: {_fmt(missing, g)}"
             + ("" if layered else " (any layer)"))
    stated = None if from_cells else f.get("cells")
    sc, s_layered = set(), True
    if stated:
        try:
            sc, s_layered, sdesc = _stated_cells(stated, g)
            if "0-based" in sdesc:
                desc += "; the stated cells are read as 0-based (flopy) indices"
        except _FORM_ERRORS as e:
            flag("cells", f"stated cells cannot be read ({e})")
        exp_planes = {i for _, i in exp}
        byplane = not (layered and s_layered)
        off = {c for c in sc if (c[1] not in exp_planes if byplane else c not in exp)}
        if off:
            flag("cells", f"stated cells outside the stated {desc}: {_fmt(off, g)}")
        notin = {c for c in sc if (c not in pc if s_layered else c[1] not in planes)}
        if notin:
            flag("cells", f"stated cells not in {'/'.join(pnames)}: {_fmt(notin, g)}" + ("" if s_layered else
                                                                                       " (any layer)"))
    elif len(by_pkg.get((str(f.get("model") or "").upper(), ptype), [])) == 1 and "point" not in loc:
        eplanes = {i for _, i in exp}
        extra = {c for c in pc if (c not in exp if layered else c[1] not in eplanes)}
        if bline is not None:      # off the line: further than half a cell from it (boundary-line rule, v2.6.3)
            _, _, size = g.boundary_cells()
            polys = g.polygons()
            extra = {c for c in extra if polys[c[1]].distance(bline) > 0.5 * size}
        if extra:
            flag("cells", f"{'/'.join(pnames)} also holds {len(extra)} cell(s) outside the stated {desc}: "
                 f"{_fmt(extra, g)} (this is the only feature stated for the package)")
    # values at the cells of the feature
    eplanes = {i for _, i in exp}                  # (built once: a set per entry made 21 537 cells take a minute)
    here = [x for x in ents if (x["cell"] in exp if layered else x["cell"][1] in eplanes)]
    if sc:
        scp = {i for _, i in sc}
        here = [x for x in here if (x["cell"] in sc if s_layered else x["cell"][1] in scp)] or here
    values = f.get("values")
    if isinstance(values, str):
        values, why = text_values(values, ftype)
        if why:
            unreadable(why)
    elif values is not None and not isinstance(values, dict):
        unreadable(f"the values {json.dumps(values)[:80]} are not an object {{\"<column>\": <number>}}")
        values = {}
    for vname, spec in (values or {}).items():
        if vname.lower() in ("concentration", "temperature") and isinstance(spec, dict) and \
                not any(k in spec for k in ("below_top", "below", "above_bottom")):
            kind = "conc" if vname.lower() == "concentration" else "temp"
            cells = {x["cell"] for x in here}
            for tname, want in spec.items():
                if not any(mn.upper() == str(tname).upper() for mt, mn, _ in SU.models(sim)):
                    flag("model", f"no transport model {tname!r} in {sim.name} (models: "
                         f"{', '.join(mn for mt, mn, _ in SU.models(sim))})")
                    continue
                try:
                    want = float(want)
                except _FORM_ERRORS:
                    flag("values", f"{vname} in model {tname}: the stated value {want!r} is not a number")
                    continue
                got, how = _ssm_value(sim, tname, here[0]["pname"] if here else pnames[0], cells, g, kind)
                bad = {c: v for c, v in got.items() if not isinstance(v, float) or not (
                    SU.close(v, want, 1e-6) or _rounded_match(spec[tname], want, v))}
                if bad:
                    c, v = next(iter(bad.items()))
                    flag("values", f"{vname} in model {tname}: stated {want:g}, the model gets {v} at "
                         f"{g.cellid(*c)} ({how}; {len(bad)} of {len(got)} cells differ)")
            continue
        vals = []
        for x in here:
            got = _column(x["cols"], vname)
            if got is None:
                continue
            try:
                want = _expected(vname.lower(), spec, x["cell"], g, lu, tu)
            except Exception as e:  # noqa: BLE001
                flag("values", f"{vname}: the stated value {spec!r} cannot be read ({e})")
                break
            vals.append((x["cell"], got, want))
        if not vals:
            cols = sorted({k for x in here for k in x["cols"]})
            if here:                                        # a value the tool does not read in this package
                _not_checked(rep, name, f"{vname!r}: {'/'.join(pnames)} has no column of that name that the tool "
                             f"reads (columns: {', '.join(cols)})")
            continue
        bad = [(c, got, want) for c, got, want in vals if want is not None and
               (not isinstance(got, float) or not (SU.close(got, want, 1e-6, 1e-9) or _rounded_match(spec, want, got)))]
        if bad:
            c, got, want = bad[0]
            flag("values", f"{vname} stated {want:.6g} ({spec}), the package holds {got} at {g.cellid(*c)} "
                 f"({len(bad)} of {len(vals)} cells differ)")
    if not fr["flags"]:
        rep.info(f"  {name}: {desc} -> " + (f"covered by the {len(planes)} cell(s) of {'/'.join(pnames)} along it"
                                             if bline is not None else
                                             f"{len(exp)} cell(s), all in {'/'.join(pnames)}")
                 + (f"; values {', '.join(values or {})} checked" if values else ""))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ws", type=Path)
    ap.add_argument("--file", type=Path)
    ap.add_argument("--trace", type=Path)
    ap.add_argument("--strict", action="store_true", help="an unanswered WARN counts as FAIL")
    ap.add_argument("--json", type=Path)
    a = ap.parse_args(argv)
    tr = SU.read_trace(a.ws, a.trace)[0] if a.trace else None
    try:
        res = check(a.ws, a.file, tr)
    except Exception as e:  # noqa: BLE001
        print(f"placement_statement {a.ws}\n[SKIP] placement_statement could not finish ({type(e).__name__}: {e})")
        return 0
    text = res["text"].replace("\n[WARN] ", "\n[FAIL] ") if a.strict else res["text"]
    print(text)
    if a.json:
        a.json.write_text(json.dumps({k: v for k, v in res.items() if k != "text"}, indent=1, default=str))
    return 1 if res["code"] or (a.strict and any(x["tag"] == "WARN" for x in res["items"])) else 0


if __name__ == "__main__":
    sys.exit(main())
