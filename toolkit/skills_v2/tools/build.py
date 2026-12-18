"""Build standard MODFLOW 6 models in about 20 lines: GWF on DIS/DISV with NPF, STO, IC and OC; CHD, WEL, RCH,
RIV, GHB, DRN and MAW; GWT, GWE and PRT coupled to the flow model with the exchange, the matching grid and the SSM
written for you. Tested on MF6 6.8.1 / flopy 3.11.0 against the gwf/gwt/gwe/prt-builder templates
(skills_v2/tools/test_agent_tools.py). For SFR, LAK, UZF, MWT/MWE, ... copy that skill's reference/ template.

Units: m and d. K in m/d, Q in m3/d (WEL q < 0 PUMPS), recharge in m/d, Ss in 1/m, conductance in m2/d,
KTW/KTS in J/d/m/C, cp in J/kg/C, rho in kg/m3. Every number may also be given as a string with its unit
("5e-5 m/s", "-350 gpm", "300 mm/yr", "2.6 W/m/K", "68 F"); it is converted by units.py (1 yr = YEAR_DAYS
= 365.25 d unless you set build.YEAR_DAYS = 365) and the conversion is printed. Every function prints what it
built. Arguments that change the physics have no default: leave one out and Python says which is missing.
Cells are 0-based cellids: (layer, row, col) on DIS (row 0 = NORTH edge), (layer, icell2d) on DISV.
Get them from coordinates (x from the west, y from the SOUTH edge) with cell_at / edge / cells_where.

Example: 1D unconfined strip, canals at both ends, recharge (python build.py prints this index):
    import sys; sys.path.insert(0, "<repo>/skills_v2/tools"); from build import *
    sim = new_sim("ws", periods=[(1.0, 1, 1.0)])                 # one steady period (no STO = steady)
    gwf = add_gwf(sim, "gwf")
    dis(gwf, nlay=1, nrow=1, ncol=300, delr=5.0, delc=1.0, top=40.0, botm=[0.0])
    npf(gwf, k="5e-5 m/s", unconfined=True)
    ic(gwf, strt=25.0)
    chd(gwf, edge(gwf, "west"), head=25.0)
    chd(gwf, edge(gwf, "east"), head=18.0)                       # a second CHD package (CHD-2)
    rch(gwf, rate="300 mm/yr")
    oc(gwf)
    run(sim)
Transport / heat / particles on top of it (before run):
    gwt = add_gwt(sim, gwf, porosity=0.3, alpha_l=10, alpha_th=1, diffc=0.0, strt=0.0)   # + aux CONCENTRATION
    gwe = add_gwe(sim, gwf, porosity=0.3, alpha_l=1, alpha_th=0.1, ktw="0.6 W/m/K", kts="2.5 W/m/K",
                  rho_s=2650, cp_s=880, rho_w=1000, cp_w=4184, strt=10.0)               # + aux TEMPERATURE
    prt = add_prt(sim, gwf, porosity=0.3, release=[(100, 0.5, 20.0)], stop_cells=package_cells(gwf, "WEL-1"))
Sources of solute / heat: give the flow package aux={"CONCENTRATION": c} (or "TEMPERATURE"); run() writes the
SSM entry of every flow package that carries the aux and warns about inflow packages that carry none.
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import units as _units  # noqa: E402
from units import convert  # noqa: E402,F401  (re-exported: from build import * gives convert too)

YEAR_DAYS = 365.25
REPO = HERE.parents[1]
DEFAULT_EXE = str(REPO / ".bin" / "mf6") if (REPO / ".bin" / "mf6").exists() else "mf6"

__all__ = ["new_sim", "add_gwf", "dis", "disv", "uniform_axis", "graded_axis", "cell_at", "edge", "cells_where",
           "mid_z", "npf", "sto", "ic", "oc", "chd", "wel", "rch", "riv", "ghb", "drn", "maw", "conductance",
           "package_cells", "add_gwt", "cnc", "src", "add_gwe", "ctp", "esl", "add_prt", "lattice", "run",
           "convert", "YEAR_DAYS"]


# ============================================================================ helpers
def _say(msg):
    print(msg, flush=True)


def _conv(v, unit, what):
    """Number, or 'VALUE UNIT' string converted to `unit` (printed); lists, arrays and dicts elementwise."""
    if v is None:
        return None
    if isinstance(v, str):
        x = _units.convert(v, unit, year_days=YEAR_DAYS)
        _say(f"  {what}: {v} = {x:.7g} {unit}")
        return x
    if isinstance(v, dict):
        return {k: _conv(e, unit, what) for k, e in v.items()}
    if isinstance(v, (list, tuple)) and any(isinstance(e, (str, list, tuple, dict)) for e in v):
        return [_conv(e, unit, what) for e in v]
    return v


def _info(model):
    """Grid arrays of a model with DIS or DISV."""
    d = model.get_package("dis") or model.get_package("disv")
    if d is None:
        raise RuntimeError(f"model {model.name}: call dis() or disv() first")
    kind = d.package_type.upper()
    nlay = int(d.nlay.get_data())
    top = np.asarray(d.top.array, float)
    botm = np.asarray(d.botm.array, float)
    ido = d.idomain.array
    ido = np.ones(botm.shape, int) if ido is None else np.asarray(ido, int).reshape(botm.shape)
    return {"kind": kind, "nlay": nlay, "top": top, "botm": botm, "idomain": ido, "pkg": d,
            "shape": botm.shape}


def _check_cells(model, cells, what):
    g = _info(model)
    if isinstance(cells, tuple) and cells and isinstance(cells[0], (int, np.integer)):
        cells = [cells]
    out = []
    for c in cells:
        c = tuple(int(v) for v in c)
        if len(c) != len(g["shape"]):
            raise ValueError(f"{what}: cellid {c} has {len(c)} indices; this {g['kind']} grid needs "
                             f"{len(g['shape'])} ({'layer, row, col' if g['kind'] == 'DIS' else 'layer, icell2d'}), "
                             "0-based. Use cell_at(model, x, y, layer=...)")
        if any(i < 0 or i >= n for i, n in zip(c, g["shape"])):
            raise ValueError(f"{what}: cellid {c} is outside the grid {g['shape']} (cellids are 0-based)")
        if g["idomain"][c] <= 0:
            raise ValueError(f"{what}: cell {c} is inactive (idomain {g['idomain'][c]})")
        out.append(c)
    if not out:
        raise ValueError(f"{what}: no cells given")
    return out


def _cell_bot_top(g, c):
    k = c[0]
    rest = c[1:]
    bot = g["botm"][c]
    top = g["top"][rest] if k == 0 else g["botm"][(k - 1, *rest)]
    return float(bot), float(top)


def _per_period(values, ncell, what):
    """values: scalar | list (one per cell) | {kper: scalar | list | None} -> {kper: array or None}."""
    if isinstance(values, dict):
        out = {}
        for k, v in values.items():
            out[int(k)] = None if v is None else _per_cell(v, ncell, what)
        return out
    return {0: _per_cell(values, ncell, what)}


def _per_cell(v, ncell, what):
    a = np.asarray(v, float).ravel()
    if a.size == 1:
        return np.full(ncell, float(a[0]))
    if a.size != ncell:
        raise ValueError(f"{what}: {a.size} values for {ncell} cells (give one value, or one per cell)")
    return a


def _pname(model, ftype, pname):
    if pname:
        return pname
    n = 1
    names = {p.package_name.upper() for p in model.packagelist}
    while f"{ftype}-{n}" in names:
        n += 1
    return f"{ftype}-{n}"


def _list_package(model, ftype, cls, cells, cols, aux, pname, extra=None):
    """Generic list package: cols = [(name, values)], aux = {NAME: values} (scalar | per cell | per period)."""
    cells = _check_cells(model, cells, ftype)
    n = len(cells)
    per = [(name, _per_period(v, n, f"{ftype} {name}")) for name, v in cols]
    auxd = {} if not aux else {str(k).upper(): _per_period(v, n, f"{ftype} aux {k}") for k, v in aux.items()}
    kpers = sorted(set().union(*[set(p) for _, p in per], *[set(p) for p in auxd.values()]))
    spd = {}
    for kp in kpers:
        def pick(d):
            keys = [k for k in d if k <= kp]
            return d[max(keys)] if keys else None      # nothing given yet for this period: no cells active
        vals = [pick(p) for _, p in per]
        if any(v is None for v in vals):
            spd[kp] = []
            continue
        avals = [pick(p) for p in auxd.values()]
        if any(a is None for a in avals):
            raise ValueError(f"{ftype}: no aux value for stress period {kp} (periods are 0-based)")
        spd[kp] = [[c, *[float(v[i]) for v in vals], *[float(a[i]) for a in avals]] for i, c in enumerate(cells)]
    pname = _pname(model, ftype, pname)
    kw = dict(stress_period_data=spd, pname=pname, save_flows=True)
    if auxd:
        kw["auxiliary"] = list(auxd)
    if extra:
        kw.update(extra)
    pkg = cls(model, **kw)
    return pkg, cells, spd


def _first(spd):
    """The first stress period with cells (or the first one)."""
    ks = [k for k in sorted(spd) if spd[k]]
    return ks[0] if ks else min(spd)


def _summ(spd, col=1):
    first = spd[_first(spd)]
    if not first:
        return "no cells in the first period"
    v = np.array([r[col] for r in first], float)
    return f"{v.min():.6g}" if np.ptp(v) == 0 else f"{v.min():.6g} .. {v.max():.6g}"


# ============================================================================ simulation
def new_sim(ws, periods, exe=None, name="sim", time_units="DAYS"):
    """Simulation + TDIS. periods: [(perlen, nstp, tsmult), ...] in DAYS (perlen may be '10 yr').
    time_units is only a label in MF6 (gwf-builder P4): every input must already be in days.
        sim = new_sim("ws", periods=[(1.0, 1, 1.0), (180.0, 36, 1.0)], exe=".bin/mf6")"""
    ws = Path(ws)
    ws.mkdir(parents=True, exist_ok=True)
    per = []
    for p in periods:
        if len(p) != 3:
            raise ValueError("each period is (perlen, nstp, tsmult), e.g. (365.0, 73, 1.0)")
        pl = _conv(p[0], "d", "perlen")
        if not (pl > 0 and int(p[1]) >= 1 and float(p[2]) > 0):
            raise ValueError(f"bad period {p}: perlen > 0, nstp >= 1, tsmult > 0")
        per.append((float(pl), int(p[1]), float(p[2])))
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=str(ws), exe_name=exe or DEFAULT_EXE)
    flopy.mf6.ModflowTdis(sim, time_units=time_units, nper=len(per), perioddata=per)
    sim._lean = {"transport": [], "prt": []}
    _say(f"new_sim: {ws} ({len(per)} period(s), {sum(p[0] for p in per):g} {time_units.lower()} in total, "
         f"{sum(p[1] for p in per)} steps; exe {exe or DEFAULT_EXE})")
    return sim


def _ims(sim, name, models, complexity, transport=False, newton=False):
    kw = dict(filename=f"{name}.ims", complexity=complexity, outer_dvclose=1e-6, inner_dvclose=1e-8,
              outer_maximum=200, inner_maximum=300)
    if transport or newton:
        kw["linear_acceleration"] = "BICGSTAB"
    ims = flopy.mf6.ModflowIms(sim, **kw)
    sim.register_ims_package(ims, models)
    return ims


def add_gwf(sim, name="gwf", newton=False, complexity="MODERATE"):
    """GWF model and its own IMS (created first, so a later GWT/GWE IMS or PRT EMS is listed after it).
    newton=True: Newton-Raphson (dry cells stay in the solution; wells in drying cells: gwf-builder P8).
        gwf = add_gwf(sim, "gwf")"""
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name, save_flows=True, newtonoptions="NEWTON" if newton else None)
    _ims(sim, name, [name], "COMPLEX" if newton and complexity == "MODERATE" else complexity, newton=newton)
    _say(f"add_gwf: model {name!r}" + (" (Newton)" if newton else "") + ", IMS registered")
    return gwf


# ============================================================================ grids
def _layers(v, nlay, shape2, what):
    a = np.asarray(v, float)
    if a.ndim == 0:
        return np.full((nlay, *shape2), float(a))
    if a.ndim == 1 and a.size == nlay:
        return np.broadcast_to(a.reshape(nlay, *([1] * len(shape2))), (nlay, *shape2)).copy()
    if a.shape == (nlay, *shape2):
        return a.copy()
    n2 = int(np.prod(shape2))
    if a.size == nlay * n2:                          # e.g. (ncol,) on a 1-row grid, (nrow, ncol) with nlay=1
        return a.reshape(nlay, *shape2).copy()
    if a.size == n2:                                 # one 2D array for every layer
        return np.broadcast_to(a.reshape(1, *shape2), (nlay, *shape2)).copy()
    raise ValueError(f"{what}: shape {a.shape} does not fit nlay={nlay} x {shape2}: give one value, one per "
                     f"layer ({nlay}), or a full array {(nlay, *shape2)}")


def _check_geometry(top, botm, idomain):
    t = np.broadcast_to(top, botm.shape[1:])
    above = np.concatenate([t[None], botm[:-1]], axis=0)
    thick = above - botm
    act = idomain > 0
    if np.any(thick[act] <= 0):
        k = np.argwhere((thick <= 0) & act)[0]
        raise ValueError(f"cell {tuple(int(i) for i in k)}: thickness {thick[tuple(k)]:g} <= 0 (botm must be below "
                         f"top and decrease with layer; botm is the BOTTOM elevation of each layer)")


def dis(model, nlay, nrow, ncol, delr, delc, top, botm, idomain=None, xorigin=0.0, yorigin=0.0):
    """Structured grid. delr: column widths (x, ncol values or one), delc: row heights (y, nrow values or one;
    row 0 is the NORTH edge), top: elevation of the model top, botm: bottom of each layer (one per layer or full
    arrays). Origin (xorigin, yorigin) = south-west corner.
        dis(gwf, nlay=3, nrow=60, ncol=80, delr=50.0, delc=50.0, top=20.0, botm=[5.0, 0.0, -30.0])"""
    nlay, nrow, ncol = int(nlay), int(nrow), int(ncol)
    delr = np.asarray(_conv(delr, "m", "delr"), float).ravel()
    delc = np.asarray(_conv(delc, "m", "delc"), float).ravel()
    delr = np.full(ncol, delr[0]) if delr.size == 1 else delr
    delc = np.full(nrow, delc[0]) if delc.size == 1 else delc
    if delr.size != ncol or delc.size != nrow:
        raise ValueError(f"delr has {delr.size} values for ncol={ncol}; delc has {delc.size} for nrow={nrow}")
    if np.any(delr <= 0) or np.any(delc <= 0):
        raise ValueError("delr and delc must be > 0")
    top = np.asarray(_conv(top, "m", "top"), float)
    top = np.full((nrow, ncol), float(top)) if top.ndim == 0 else top.reshape(nrow, ncol)
    botm = _layers(_conv(botm, "m", "botm"), nlay, (nrow, ncol), "botm")
    ido = np.ones((nlay, nrow, ncol), int) if idomain is None else _layers(idomain, nlay, (nrow, ncol),
                                                                              "idomain").astype(int)
    _check_geometry(top, botm, ido)
    cls = {"gwf": flopy.mf6.ModflowGwfdis, "gwt": flopy.mf6.ModflowGwtdis, "gwe": flopy.mf6.ModflowGwedis,
           "prt": flopy.mf6.ModflowPrtdis}[model.model_type[:3]]
    cls(model, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=top, botm=botm, idomain=ido,
        xorigin=xorigin, yorigin=yorigin, length_units="METERS")
    _say(f"dis: {nlay} x {nrow} x {ncol} cells, x {xorigin:g}..{xorigin + delr.sum():g} m, "
         f"y {yorigin:g}..{yorigin + delc.sum():g} m, top {top.min():g}..{top.max():g}, "
         f"bottom {botm[-1].min():g}..{botm[-1].max():g} m")


def disv(model, vertices, cell2d, top, botm, idomain=None, xorigin=0.0, yorigin=0.0):
    """Vertex grid (DISV). vertices: [(iv, x, y)], cell2d: [(icell2d, xc, yc, nvert, iv1, iv2, ...)] (vertices
    CLOCKWISE), e.g. from flopy Gridgen.get_gridprops_disv() or flopy.utils.voronoi; top: one value or ncpl;
    botm: one per layer or (nlay, ncpl).
        disv(gwf, vertices=gp["vertices"], cell2d=gp["cell2d"], top=20.0, botm=[0.0])"""
    ncpl = len(cell2d)
    b = np.asarray(_conv(botm, "m", "botm"), float)
    if b.ndim == 2:
        nlay = b.shape[0]                          # (nlay, ncpl)
    elif b.ndim == 1 and b.size == ncpl and ncpl > 1:
        nlay = 1                                   # one layer, a bottom per cell
    else:
        nlay = max(1, b.size)                      # one value, or one per layer
    botm = _layers(b, nlay, (ncpl,), "botm")
    top = np.asarray(_conv(top, "m", "top"), float)
    top = np.full(ncpl, float(top)) if top.ndim == 0 else top.reshape(ncpl)
    ido = np.ones((nlay, ncpl), int) if idomain is None else _layers(idomain, nlay, (ncpl,), "idomain").astype(int)
    _check_geometry(top, botm, ido)
    cls = {"gwf": flopy.mf6.ModflowGwfdisv, "gwt": flopy.mf6.ModflowGwtdisv, "gwe": flopy.mf6.ModflowGwedisv,
           "prt": flopy.mf6.ModflowPrtdisv}[model.model_type[:3]]
    cls(model, nlay=nlay, ncpl=ncpl, nvert=len(vertices), top=top, botm=botm, idomain=ido,
        vertices=[list(v) for v in vertices], cell2d=[list(c) for c in cell2d], xorigin=xorigin, yorigin=yorigin,
        length_units="METERS")
    _say(f"disv: {nlay} layer(s) x {ncpl} cells, {len(vertices)} vertices")


def uniform_axis(length, d):
    """Cell widths for an axis of `length` m split into cells of about d m (n = round(length / d))."""
    n = max(1, int(round(float(length) / float(d))))
    return np.full(n, float(length) / n)


def graded_axis(x0, x1, focus, d_core, core, grow, d_max):
    """Cell widths from x0 to x1 (sum exact) with cells of d_core m over focus +- core (a cell CENTRED on focus),
    growing by `grow` per cell outward up to d_max. Use one for delr (x) and one for delc (y; delc runs
    NORTH to SOUTH, so reverse it: delc = graded_axis(...)[::-1]).
        d = graded_axis(0, 2000, focus=1000, d_core=2, core=20, grow=1.15, d_max=25)"""
    x0, x1, focus, d_core, core, grow, d_max = map(float, (x0, x1, focus, d_core, core, grow, d_max))
    if not (x0 < focus < x1) or d_core <= 0 or grow < 1 or d_max < d_core:
        raise ValueError("need x0 < focus < x1, d_core > 0, grow >= 1, d_max >= d_core")
    nh = max(0, int(round((core - d_core / 2) / d_core)))
    lo_edge, hi_edge = focus - d_core * (nh + 0.5), focus + d_core * (nh + 0.5)
    if lo_edge < x0 or hi_edge > x1:
        raise ValueError("the core zone reaches beyond the axis ends: reduce core or move focus")

    def side(length):
        out, w = [], d_core
        while sum(out) < length - 1e-9:
            w = min(w * grow, d_max)
            out.append(w)
        if not out:
            return []
        f = length / sum(out)                    # shrink every cell a little so the side fits exactly
        return [v * f for v in out]

    left, right = side(lo_edge - x0), side(x1 - hi_edge)
    w = np.array(left[::-1] + [d_core] * (2 * nh + 1) + right)
    return w


def cell_at(model, x, y, z=None, layer=None):
    """0-based cellid of the cell holding (x, y) (x from the west, y from the SOUTH edge): (layer, row, col) on
    DIS, (layer, icell2d) on DISV. z = an ELEVATION picks the layer; else layer (required if nlay > 1).
        w = cell_at(gwf, 905.0, 405.0, layer=2)"""
    g = _info(model)
    mg = model.modelgrid
    if z is not None:
        c = mg.intersect(float(x), float(y), float(z))
        c = tuple(int(v) for v in np.atleast_1d(c))
        if any(v is None for v in c):
            raise ValueError(f"({x}, {y}, z={z}) is outside the grid")
        return c
    if layer is None:
        if g["nlay"] > 1:
            raise ValueError(f"cell_at: the grid has {g['nlay']} layers: pass layer= (0-based) or z= (an elevation)")
        layer = 0
    rc = mg.intersect(float(x), float(y))
    rc = tuple(int(v) for v in np.atleast_1d(rc))
    return (int(layer), *rc)


def _centres(model):
    mg = model.modelgrid
    return np.asarray(mg.xcellcenters), np.asarray(mg.ycellcenters)


def cells_where(model, fn, layers=None):
    """Active cellids whose CENTRE (x, y) satisfies fn(x, y) (numpy-friendly), in the given layers (default all).
        pit = cells_where(gwf, lambda x, y: (700 <= x) & (x <= 780) & (370 <= y) & (y <= 430), layers=[0])"""
    g = _info(model)
    xc, yc = _centres(model)
    mask = np.asarray(fn(xc, yc), bool)
    lays = range(g["nlay"]) if layers is None else [int(k) for k in np.atleast_1d(layers)]
    out = []
    for k in lays:
        for idx in zip(*np.nonzero(mask)):
            c = (k, *[int(i) for i in idx])
            if g["idomain"][c] > 0:
                out.append(c)
    return out


def edge(model, side, layers=None):
    """Active cellids along a map edge: side = "west" | "east" | "north" | "south" | "all" (DIS: first/last
    column or row; DISV: cells touching that side of the grid extent), in the given layers (default all).
        chd(gwf, edge(gwf, "west", layers=[0]), head=12.0)"""
    side = side.lower()
    if side not in ("west", "east", "north", "south", "all"):
        raise ValueError("side must be west, east, north, south or all")
    g = _info(model)
    lays = range(g["nlay"]) if layers is None else [int(k) for k in np.atleast_1d(layers)]
    if g["kind"] == "DIS":
        nrow, ncol = g["shape"][1:]
        sel = {"west": [(i, 0) for i in range(nrow)], "east": [(i, ncol - 1) for i in range(nrow)],
               "north": [(0, j) for j in range(ncol)], "south": [(nrow - 1, j) for j in range(ncol)]}
        rc = sel["west"] + sel["east"] + sel["north"] + sel["south"] if side == "all" else sel[side]
        rc = list(dict.fromkeys(rc))
    else:
        mg = model.modelgrid
        x0, x1, y0, y1 = mg.extent
        tol = 1e-6 * max(x1 - x0, y1 - y0)
        verts = mg.verts
        rc = []
        for i, iv in enumerate(mg.iverts):
            xs, ys = verts[iv, 0], verts[iv, 1]
            hit = {"west": np.any(np.abs(xs - x0) < tol), "east": np.any(np.abs(xs - x1) < tol),
                   "south": np.any(np.abs(ys - y0) < tol), "north": np.any(np.abs(ys - y1) < tol)}
            if (side == "all" and any(hit.values())) or (side != "all" and hit[side]):
                rc.append((i,))
    out = [(k, *c) for k in lays for c in rc if g["idomain"][(k, *c)] > 0]
    return out


def mid_z(model, x, y, layer):
    """Elevation of the middle of `layer` (0-based) at (x, y): a release z for PRT."""
    c = cell_at(model, x, y, layer=layer)
    bot, top = _cell_bot_top(_info(model), c)
    return 0.5 * (bot + top)


# ============================================================================ flow properties
def npf(model, k, unconfined, k33=None, k22=None, xt3d=False):
    """NPF. k: horizontal K (m/d; one value, one per layer, or a full array). unconfined: True (convertible,
    icelltype=1, T follows the water table), False (confined, T = K*b), or one bool per layer. k33: vertical K
    (default None = k33 equal to k, MF6's rule); k22 likewise. Saves specific discharge and saturation (needed
    by GWT/GWE/PRT).
        npf(gwf, k=[8.0, 0.01, 40.0], k33=[0.8, 1e-3, 4.0], unconfined=[True, False, False])"""
    g = _info(model)
    shp2 = g["shape"][1:]
    karr = _layers(_conv(k, "m/d", "k"), g["nlay"], shp2, "k")
    if np.any(karr[g["idomain"] > 0] <= 0):
        raise ValueError("k must be > 0 in every active cell")
    ict = np.asarray(unconfined, bool).astype(int).ravel()
    if ict.size == 1:
        ict = np.full(g["nlay"], int(ict[0]))
    if ict.size != g["nlay"]:
        raise ValueError(f"unconfined: give one bool or one per layer ({g['nlay']})")
    kw = dict(icelltype=ict.tolist(), k=karr, save_specific_discharge=True, save_saturation=True,
              save_flows=True)
    note = ""
    if k33 is not None:
        kw["k33"] = _layers(_conv(k33, "m/d", "k33"), g["nlay"], shp2, "k33")
        note += f", k33 {kw['k33'].min():.4g}..{kw['k33'].max():.4g}"
    else:
        note += ", k33 = k (isotropic)"
    if k22 is not None:
        kw["k22"] = _layers(_conv(k22, "m/d", "k22"), g["nlay"], shp2, "k22")
    if xt3d:
        kw["xt3doptions"] = True
    flopy.mf6.ModflowGwfnpf(model, **kw)
    _say(f"npf: k {karr.min():.4g}..{karr.max():.4g} m/d{note}; icelltype per layer {ict.tolist()} "
         f"({'unconfined/convertible' if ict.any() else 'confined'})")


def sto(model, transient, ss=None, sy=None, storativity=None, thickness=None, iconvert=None):
    """STO. transient: True (every period transient), False (steady), or {kper: bool}, e.g. {0: False, 1: True}
    = steady first period then transient (later periods keep the last setting). ss: specific storage 1/m;
    or storativity=S with thickness=b (m) -> ss = S/b. sy: specific yield (required when any layer is
    convertible). iconvert: default = the NPF icelltype of each layer (unconfined layers convert).
        sto(gwf, transient={0: False, 1: True}, ss=1e-5, sy=0.2)"""
    g = _info(model)
    shp2 = g["shape"][1:]
    if storativity is not None:
        if ss is not None:
            raise ValueError("give ss or storativity (+ thickness), not both")
        if thickness is None:
            raise ValueError("storativity needs thickness= (aquifer thickness in m): Ss = S / b")
        b = _conv(thickness, "m", "thickness")
        ss = float(storativity) / float(b)
        _say(f"  sto: storativity {storativity:g} / thickness {b:g} m = Ss {ss:.6g} 1/m")
    if ss is None:
        raise ValueError("sto needs ss (1/m) or storativity + thickness")
    ssa = _layers(_conv(ss, "1/m", "ss"), g["nlay"], shp2, "ss")
    npfp = model.get_package("npf")
    if iconvert is None:
        if npfp is None:
            raise ValueError("call npf() before sto(), or pass iconvert")
        iconvert = np.asarray(npfp.icelltype.array).reshape(g["shape"])
        iconvert = (np.asarray(iconvert) != 0).astype(int)
    else:
        iconvert = _layers(iconvert, g["nlay"], shp2, "iconvert").astype(int)
    conv_any = bool(np.any(iconvert[g["idomain"] > 0] != 0))
    if isinstance(transient, dict):
        tr = {int(k): bool(v) for k, v in transient.items()}
    else:
        tr = {0: bool(transient)}
    if conv_any and any(tr.values()) and sy is None:
        raise ValueError("convertible (unconfined) layers in a transient model need sy (specific yield)")
    sya = _layers(_conv(sy, "", "sy") if sy is not None else 0.0, g["nlay"], shp2, "sy")
    kw = dict(iconvert=iconvert, ss=ssa, sy=sya, save_flows=True,
              steady_state={k: True for k, v in tr.items() if not v} or None,
              transient={k: True for k, v in tr.items() if v} or None)
    flopy.mf6.ModflowGwfsto(model, **kw)
    _say(f"sto: periods {tr} (True = transient), ss {ssa.min():.4g}..{ssa.max():.4g} 1/m, "
         f"sy {sya.min():.4g}..{sya.max():.4g}, iconvert per layer {[int(iconvert[k].max()) for k in range(g['nlay'])]}")


def ic(model, strt):
    """Initial head (GWF, m), concentration (GWT) or temperature (GWE, C): one value, one per layer, or an array.
        ic(gwf, strt=20.0);  ic(gwt, strt=c0_array)"""
    g = _info(model)
    mt = model.model_type[:3]
    unit = {"gwf": "m", "gwe": "C"}.get(mt)
    s = _layers(_conv(strt, unit, "strt") if unit else strt, g["nlay"], g["shape"][1:], "strt")
    cls = {"gwf": flopy.mf6.ModflowGwfic, "gwt": flopy.mf6.ModflowGwtic, "gwe": flopy.mf6.ModflowGweic}[mt]
    cls(model, strt=s)
    msg = f"ic ({mt}): strt {s.min():.6g}..{s.max():.6g}"
    if mt == "gwf":
        npfp = model.get_package("npf")
        if npfp is not None:
            ict = np.asarray(npfp.icelltype.array).reshape(g["shape"])
            dry = (s < g["botm"]) & (ict != 0) & (g["idomain"] > 0)
            if dry.any():
                msg += f"; NOTE {int(dry.sum())} convertible cells start below their bottom (dry; gwf-builder P11)"
    _say(msg)


def oc(model):
    """Output control: save heads / concentrations / temperatures and budgets at EVERY step and print every budget
    (needed by check_all.py and answer.py). Files: <name>.hds | .ucn, <name>.cbc."""
    mt = model.model_type[:3]
    n = model.name
    if mt == "gwf":
        flopy.mf6.ModflowGwfoc(model, head_filerecord=f"{n}.hds", budget_filerecord=f"{n}.cbc",
                               saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    elif mt == "gwt":
        flopy.mf6.ModflowGwtoc(model, concentration_filerecord=f"{n}.ucn", budget_filerecord=f"{n}.cbc",
                               saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
                               printrecord=[("BUDGET", "ALL")])
    elif mt == "gwe":
        flopy.mf6.ModflowGweoc(model, temperature_filerecord=f"{n}.ucn", budget_filerecord=f"{n}.cbc",
                               saverecord=[("TEMPERATURE", "ALL"), ("BUDGET", "ALL")],
                               printrecord=[("BUDGET", "ALL")])
    else:
        raise ValueError("oc() is for GWF, GWT and GWE; add_prt() writes the PRT output itself")
    _say(f"oc ({mt}): every step saved to {n}.{'hds' if mt == 'gwf' else 'ucn'} and {n}.cbc")


# ============================================================================ boundaries
def chd(model, cells, head, aux=None, pname=None):
    """Constant head (m) in `cells`. head: one value, one per cell, or {kper: value(s)}. aux: {"CONCENTRATION": c}
    or {"TEMPERATURE": t} = the value carried by water flowing IN through these cells.
        chd(gwf, edge(gwf, "west"), head=25.0, aux={"CONCENTRATION": 0.0})"""
    pkg, cells, spd = _list_package(model, "CHD", flopy.mf6.ModflowGwfchd, cells,
                                    [("head", _conv(head, "m", "head"))], aux, pname)
    g = _info(model)
    low = [c for c, r in zip(cells, spd[_first(spd)]) if r and r[1] < _cell_bot_top(g, c)[0]]
    _say(f"chd {pkg.package_name.upper()}: {len(cells)} cells, head {_summ(spd)} m" + _auxtxt(aux)
         + (f"; NOTE {len(low)} heads below the cell bottom" if low else ""))
    return pkg


def wel(model, cells, q, aux=None, pname=None, auto_flow_reduce=None):
    """Wells. q in m3/d, MF6 sign: q < 0 PUMPS (extracts), q > 0 injects. One value, one per cell, or
    {kper: value(s)} (e.g. {0: 0.0, 1: -500.0}: off in period 0, pumping from period 1). aux: {"CONCENTRATION": c}
    = concentration of INJECTED water (pumped water leaves at the cell value). auto_flow_reduce: e.g. 0.1 lets an
    unconfined well reduce its rate as its cell dries (with add_gwf(newton=True); gwf-builder P8).
        wel(gwf, [cell_at(gwf, 2525, 1525, layer=2)], q="-650 gpm")"""
    extra = {"auto_flow_reduce": auto_flow_reduce} if auto_flow_reduce else None
    pkg, cells, spd = _list_package(model, "WEL", flopy.mf6.ModflowGwfwel, cells,
                                    [("q", _conv(q, "m3/d", "q"))], aux, pname, extra)
    k0 = _first(spd)
    tot = sum(r[1] for r in spd[k0]) if spd[k0] else 0.0
    kind = "PUMPING" if tot < 0 else ("INJECTION" if tot > 0 else "zero")
    _say(f"wel {pkg.package_name.upper()}: {len(cells)} well(s), total q = {tot:.6g} m3/d in period {k0} ({kind}; "
         f"q < 0 pumps)" + _auxtxt(aux) + (f"; rows per period {[len(spd[k]) for k in sorted(spd)]} for periods "
                                           f"{sorted(spd)}" if len(spd) > 1 else ""))
    return pkg


def rch(model, rate, aux=None, pname=None):
    """Recharge (m/d) on the top active cell of each column, as an array (RCHA): one value, a 2D array
    (nrow, ncol) or (ncpl,), or {kper: value or array}. aux: {"CONCENTRATION": c} of the recharge water.
        rch(gwf, rate="300 mm/yr");  rch(gwf, rate={0: 1e-3, 1: 0.0})"""
    g = _info(model)
    shp2 = g["shape"][1:]
    r = _conv(rate, "m/d", "recharge")
    rd = r if isinstance(r, dict) else {0: r}
    rec = {}
    for kp, v in rd.items():
        a = np.asarray(v, float)
        rec[int(kp)] = np.full(shp2, float(a)) if a.ndim == 0 else a.reshape(shp2)
    kw = dict(recharge=rec, pname=_pname(model, "RCH", pname), save_flows=True)
    if aux:
        names = [str(k).upper() for k in aux]
        kw["auxiliary"] = names
        av = {}
        for kp in rec:
            vals = []
            for k in aux:
                v = aux[k][max(x for x in aux[k] if x <= kp)] if isinstance(aux[k], dict) else aux[k]
                vals.append(np.full(shp2, float(v)) if np.ndim(v) == 0 else np.asarray(v, float).reshape(shp2))
            av[kp] = vals
        kw["aux"] = av
    pkg = flopy.mf6.ModflowGwfrcha(model, **kw)
    a0 = rec[min(rec)]
    _say(f"rch {pkg.package_name.upper()} (RCHA): {a0.min():.6g}..{a0.max():.6g} m/d in period {min(rec)}"
         + (f", periods {sorted(rec)}" if len(rec) > 1 else "") + _auxtxt(aux))
    return pkg


def riv(model, cells, stage, cond, rbot, aux=None, pname=None):
    """River: stage (m), cond (m2/d per cell = K_bed * length * width / bed thickness; see conductance()),
    rbot (m, riverbed bottom). Leakage to the aquifer is capped at cond*(stage - rbot) once the head drops below
    rbot (gwf-builder P9). One value, one per cell, or {kper: ...}. aux: {"CONCENTRATION": c} of river water.
        riv(gwf, cells_where(gwf, lambda x, y: abs(x - 905) < 5, layers=[0]), stage=10.0, cond=15.0, rbot=9.0)"""
    st, rb = _conv(stage, "m", "stage"), _conv(rbot, "m", "rbot")
    pkg, cells, spd = _list_package(model, "RIV", flopy.mf6.ModflowGwfriv, cells,
                                    [("stage", st), ("cond", _conv(cond, "m2/d", "cond")), ("rbot", rb)], aux, pname)
    g = _info(model)
    for kp, rows in spd.items():
        for c, r in zip(cells, rows):
            if r[1] < r[3]:
                raise ValueError(f"RIV cell {c} period {kp}: stage {r[1]:g} < rbot {r[3]:g} (MF6 stops; gwf-builder P16)")
    below = [c for c, r in zip(cells, spd[_first(spd)]) if r and r[3] < _cell_bot_top(g, c)[0]]
    _say(f"riv {pkg.package_name.upper()}: {len(cells)} cells, stage {_summ(spd, 1)} m, cond {_summ(spd, 2)} m2/d, "
         f"rbot {_summ(spd, 3)} m" + _auxtxt(aux) + (f"; NOTE {len(below)} rbot below the cell bottom" if below else ""))
    return pkg


def ghb(model, cells, bhead, cond, aux=None, pname=None):
    """General head: bhead (m), cond (m2/d per cell). No cap on the exchange (unlike RIV). aux as for chd.
        ghb(gwf, edge(gwf, "east", layers=[2]), bhead=14.0, cond=conductance(40, 2000, 50, 30))
    (for a boundary at distance L: cond = K * (b * w) / L with the cross-section b*w)"""
    pkg, cells, spd = _list_package(model, "GHB", flopy.mf6.ModflowGwfghb, cells,
                                    [("bhead", _conv(bhead, "m", "bhead")), ("cond", _conv(cond, "m2/d", "cond"))],
                                    aux, pname)
    _say(f"ghb {pkg.package_name.upper()}: {len(cells)} cells, bhead {_summ(spd, 1)} m, cond {_summ(spd, 2)} m2/d"
         + _auxtxt(aux))
    return pkg


def drn(model, cells, elev, cond, pname=None):
    """Drain: removes water when head > elev; cond (m2/d per cell). Never adds water (a gaining-only creek,
    tile drain, seepage face).
        drn(gwf, creek_cells, elev=elevations, cond=36.0)"""
    pkg, cells, spd = _list_package(model, "DRN", flopy.mf6.ModflowGwfdrn, cells,
                                    [("elev", _conv(elev, "m", "elev")), ("cond", _conv(cond, "m2/d", "cond"))],
                                    None, pname)
    _say(f"drn {pkg.package_name.upper()}: {len(cells)} cells, elev {_summ(spd, 1)} m, cond {_summ(spd, 2)} m2/d")
    return pkg


def maw(model, wells, pname=None, flowing_wells=False):
    """Multi-aquifer wells (maw-builder). wells: one dict per well with
        x, y (or cells=[cellid, ...])  position; layers=[0-based layers screened] with x, y
        radius   bore RADIUS in m (a "16-inch well" has radius 0.2032 m; maw-builder P3)
        condeqn  "THIEM" | "CUMULATIVE" (Thiem + skin) | "SKIN" (skin loss only) | "MEAN" | "SPECIFIED" (P2)
        rate     m3/d, < 0 PUMPS; or {kper: rate}
        strt     initial well head (m), at or above the well bottom
        hk_skin, radius_skin   skin K (m/d) and outer radius (m) for CUMULATIVE / SKIN / MEAN
        bottom   well bottom (default: bottom of the deepest screened cell)
        settings extra perioddata rows of period 0, e.g. [("rate_scaling", 1.0, 1.0)] (+ add_gwf(newton=True)),
                 [("head_limit", 9.0)], [("flowing_well", 15.0, 100.0, 1.0)]
    Each connection spans its whole cell: THIEM / SKIN / CUMULATIVE ignore a partial screen (P4), so split
    the layers at the screen. Writes <model>.maw.hds (the WELL-BORE head, P1; read it with answer.well_head)
    and <model>.maw.cbc. One package for all wells; wells are numbered 1, 2, ... in MF6 output.
        maw(gwf, [dict(x=950, y=1500, layers=[1], radius="8 in", condeqn="CUMULATIVE", hk_skin=2.0,
                       radius_skin=0.2432, rate="-20 L/s", strt=28.0)])"""
    g = _info(model)
    pkd, conn, per = [], [], {}
    for iw, w in enumerate(wells):
        w = dict(w)
        for key in ("radius", "condeqn", "rate", "strt"):
            if key not in w:
                raise ValueError(f"maw well {iw + 1}: '{key}' is required")
        if "cells" in w:
            cells = _check_cells(model, w["cells"], f"MAW well {iw + 1}")
        else:
            if "x" not in w or "y" not in w or "layers" not in w:
                raise ValueError(f"maw well {iw + 1}: give x, y and layers=[...] (0-based), or cells=[...]")
            cells = [cell_at(model, w["x"], w["y"], layer=k) for k in np.atleast_1d(w["layers"])]
        r = float(_conv(w["radius"], "m", "radius"))
        ce = str(w["condeqn"]).upper()
        if ce not in ("THIEM", "SKIN", "CUMULATIVE", "MEAN", "SPECIFIED"):
            raise ValueError(f"maw well {iw + 1}: condeqn {ce!r} (THIEM, SKIN, CUMULATIVE, MEAN or SPECIFIED)")
        hk = _conv(w.get("hk_skin", 0.0), "m/d" if ce != "SPECIFIED" else "m2/d", "hk_skin")
        rs = _conv(w.get("radius_skin", 0.0), "m", "radius_skin")
        if ce in ("SKIN", "CUMULATIVE", "MEAN") and (not hk or not rs):
            raise ValueError(f"maw well {iw + 1}: {ce} needs hk_skin and radius_skin")
        bots = [_cell_bot_top(g, c) for c in cells]
        bottom = float(_conv(w.get("bottom", min(b for b, _ in bots)), "m", "bottom"))
        strt = float(_conv(w["strt"], "m", "strt"))
        if strt < bottom:
            raise ValueError(f"maw well {iw + 1}: strt {strt} below the well bottom {bottom} (MF6 stops; P16)")
        pkd.append([iw, r, bottom, strt, ce, len(cells)])
        for ic_, (c, (b, t)) in enumerate(zip(cells, bots)):
            conn.append([iw, ic_, c, t, b, hk, rs])
        rate = _conv(w["rate"], "m3/d", "rate")
        for kp, q in (rate.items() if isinstance(rate, dict) else [(0, rate)]):
            per.setdefault(int(kp), []).append([iw, "rate", float(q)])
        for row in w.get("settings", []):
            per.setdefault(0, []).append([iw, *row])
    pname = _pname(model, "MAW", pname)
    n = model.name
    pkg = flopy.mf6.ModflowGwfmaw(model, pname=pname, nmawwells=len(pkd), packagedata=pkd, connectiondata=conn,
                                  perioddata=per, save_flows=True, print_head=True, flowing_wells=flowing_wells or None,
                                  head_filerecord=f"{n}.maw.hds", budget_filerecord=f"{n}.maw.cbc")
    for iw, row in enumerate(pkd):
        cl = [c[2] for c in conn if c[0] == iw]
        rr = [p[2] for kp in sorted(per) for p in per[kp] if p[0] == iw and p[1] == "rate"]
        _say(f"maw {pname.upper()} well {iw + 1}: cells {cl}, radius {row[1]:g} m, {row[4]}, bottom {row[2]:g} m, "
             f"strt {row[3]:g} m, rate {rr} m3/d (< 0 pumps); bore head -> {n}.maw.hds")
    return pkg


def conductance(k, length, width, thickness):
    """Bed or boundary conductance C = K * length * width / thickness (m2/d); prints the formula.
        cond = conductance("0.3 m/d", length=12.5, width=6.0, thickness=0.5)   # 45 m2/d"""
    k = _conv(k, "m/d", "K")
    length, width, thickness = (_conv(v, "m", n) for v, n in ((length, "length"), (width, "width"),
                                                                (thickness, "thickness")))
    c = float(k) * float(length) * float(width) / float(thickness)
    _say(f"conductance: {k:g} m/d x {length:g} m x {width:g} m / {thickness:g} m = {c:.6g} m2/d")
    return c


def _auxtxt(aux):
    if not aux:
        return ""
    return "; aux " + ", ".join(f"{k}={v if np.ndim(v) == 0 and not isinstance(v, dict) else '...'}"
                                for k, v in aux.items())


def package_cells(model, pname):
    """0-based cellids of a list package (e.g. "WEL-1", "DRN-1") in its first stress period; for stop zones,
    capture counts and checks."""
    p = model.get_package(pname.lower())
    if p is None:
        raise KeyError(f"no package {pname!r} in {model.name}: {[q.package_name for q in model.packagelist]}")
    spd = p.stress_period_data.get_data()
    rec = spd[min(spd)]
    return [tuple(int(v) for v in c) for c in rec["cellid"]]


# ============================================================================ transport (GWT / GWE)
def _copy_grid(src, dst):
    g = _info(src)
    d = g["pkg"]
    if g["kind"] == "DIS":
        dis(dst, g["nlay"], int(d.nrow.get_data()), int(d.ncol.get_data()), np.asarray(d.delr.array),
            np.asarray(d.delc.array), g["top"], g["botm"], idomain=g["idomain"],
            xorigin=d.xorigin.get_data() or 0.0, yorigin=d.yorigin.get_data() or 0.0)
    else:
        verts = [tuple(v) for v in d.vertices.get_data()]
        c2d = [tuple(v for v in c if v is not None) for c in d.cell2d.get_data()]
        disv(dst, verts, c2d, g["top"], g["botm"], idomain=g["idomain"],
             xorigin=d.xorigin.get_data() or 0.0, yorigin=d.yorigin.get_data() or 0.0)


def add_gwt(sim, gwf, porosity, alpha_l, alpha_th, diffc, strt, name="gwt", alpha_th2=None, alpha_tv=None,
            scheme="TVD", aux="CONCENTRATION", decay=None, half_life=None, sorption=None, bulk_density=None,
            kd=None, decay_sorbed=None, half_life_sorbed=None, xt3d=True):
    """GWT model on the GWF grid (identical DIS/DISV copied, gwt-builder P7) with its own IMS after the GWF IMS,
    MST (porosity = mobile porosity), ADV (TVD), DSP, IC, OC and the GWF6-GWT6 exchange. alpha_l / alpha_th (m),
    diffc (m2/d; "1e-9 m2/s" works), strt (initial concentration). The SSM is written by run(): every GWF
    package with an auxiliary named `aux` becomes a source (gwt-builder P1).
    First-order decay of the dissolved phase: decay (1/d) or half_life ("2 yr"; decay = ln 2 / half_life).
    Linear sorption: sorption="linear", bulk_density (kg/m3; "1.6 g/cm3"), kd (m3/kg; "0.25 L/kg"); with decay
    you must also say how the SORBED phase decays: decay_sorbed / half_life_sorbed (the same value if the
    half-life applies to both phases, 0 if only the dissolved phase decays).
        gwt = add_gwt(sim, gwf, porosity=0.25, alpha_l=0.5, alpha_th=0.05, diffc=0.0, strt=0.0)
        gwt = add_gwt(sim, gwf, 0.3, 8.0, 0.8, diffc=0.0, strt=0.0, half_life="2 yr", sorption="linear",
                      bulk_density="1.6 g/cm3", kd="0.25 L/kg", half_life_sorbed="2 yr")"""
    return _add_transport(sim, gwf, "gwt", name, porosity, alpha_l, alpha_th, alpha_th2, alpha_tv, scheme, aux,
                          strt, xt3d, diffc=diffc, decay=_rate(decay, half_life, "decay"), sorption=sorption,
                          bulk_density=bulk_density, kd=kd,
                          decay_sorbed=_rate(decay_sorbed, half_life_sorbed, "decay_sorbed"))


def _rate(rate, half_life, what):
    if rate is not None and half_life is not None:
        raise ValueError(f"give {what} or its half-life, not both")
    if half_life is None:
        return _conv(rate, "1/d", what)
    h = _conv(half_life, "d", f"{what} half-life")
    k = float(np.log(2.0) / h)
    _say(f"  {what}: ln 2 / {h:.6g} d = {k:.6g} 1/d")
    return k


def add_gwe(sim, gwf, porosity, alpha_l, alpha_th, ktw, kts, rho_s, cp_s, rho_w, cp_w, strt, name="gwe",
            alpha_th2=None, alpha_tv=None, scheme="TVD", aux="TEMPERATURE", xt3d=True):
    """GWE model on the GWF grid with its own IMS, EST, ADV (TVD), CND, IC, OC and the GWF6-GWE6 exchange.
    ktw / kts: thermal conductivity of water / solid grains in J/d/m/C (pass "0.6 W/m/K": x 86400, gwe-builder P1);
    rho_s: GRAIN density kg/m3 (not bulk, P4); cp_s, cp_w: J/kg/C (not kJ, P4); rho_w kg/m3; strt: initial T (C).
    SSM written by run() from the flow packages carrying aux TEMPERATURE (P2: ambient inflow needs it too).
        gwe = add_gwe(sim, gwf, porosity=0.3, alpha_l=1.0, alpha_th=0.1, ktw="0.6 W/m/K", kts="2.6 W/m/K",
                      rho_s=2650, cp_s=820, rho_w=1000, cp_w=4184, strt=12.0)"""
    return _add_transport(sim, gwf, "gwe", name, porosity, alpha_l, alpha_th, alpha_th2, alpha_tv, scheme, aux,
                          strt, xt3d, ktw=ktw, kts=kts, rho_s=rho_s, cp_s=cp_s, rho_w=rho_w, cp_w=cp_w)


def _add_transport(sim, gwf, kind, name, porosity, alpha_l, alpha_th, alpha_th2, alpha_tv, scheme, aux, strt,
                   xt3d, **p):
    if not hasattr(sim, "_lean"):
        sim._lean = {"transport": [], "prt": []}
    if gwf.get_package("npf") is None:
        raise RuntimeError("build the GWF model (dis, npf, ...) before add_gwt / add_gwe")
    days = sim.tdis.time_units.get_data().upper() in ("DAYS", "D")
    M = flopy.mf6
    m = (M.ModflowGwt if kind == "gwt" else M.ModflowGwe)(sim, modelname=name, save_flows=True)
    _ims(sim, name, [name], "MODERATE", transport=True)
    _copy_grid(gwf, m)
    ic(m, strt)
    por = _conv(porosity, "", "porosity")
    al, at = _conv(alpha_l, "m", "alpha_l"), _conv(alpha_th, "m", "alpha_th")
    at2 = _conv(alpha_th2, "m", "alpha_th2")
    atv = _conv(alpha_tv, "m", "alpha_tv")
    if kind == "gwt":
        dc = _conv(p["diffc"], "m2/d", "diffc")
        mst = dict(porosity=por, save_flows=True)
        if p["decay"] is not None:
            mst.update(first_order_decay=True, decay=p["decay"])
        if p["sorption"]:
            if p["bulk_density"] is None or p["kd"] is None:
                raise ValueError("sorption needs bulk_density (kg/m3) and kd (m3/kg)")
            mst.update(sorption=p["sorption"], bulk_density=_conv(p["bulk_density"], "kg/m3", "bulk_density"),
                       distcoef=_conv(p["kd"], "m3/kg", "kd"))
            if p["decay"] is not None:
                if p["decay_sorbed"] is None:
                    raise ValueError("decay with sorption: give decay_sorbed or half_life_sorbed (the same value if "
                                     "the sorbed phase decays too, 0 if it does not)")
                mst["decay_sorbed"] = p["decay_sorbed"]
        elif p["decay_sorbed"] is not None:
            raise ValueError("decay_sorbed without sorption")
        M.ModflowGwtmst(m, **mst)
        M.ModflowGwtadv(m, scheme=scheme)
        M.ModflowGwtdsp(m, alh=al, ath1=at, ath2=at2, atv=atv, diffc=dc, xt3d_off=None if xt3d else True)
        _say(f"add_gwt {name!r}: porosity {por}, alpha_l {al} m, alpha_th {at} m, diffc {dc} m2/d, ADV {scheme}"
             + (f", decay {mst.get('decay'):.6g} 1/d" if p["decay"] is not None else "")
             + (f", sorption {p['sorption']} rho_b {mst['bulk_density']:.6g} kg/m3 kd {mst['distcoef']:.6g} m3/kg"
                if p["sorption"] else "")
             + (f", sorbed decay {mst['decay_sorbed']:.6g} 1/d" if "decay_sorbed" in mst else ""))
    else:
        ktw, kts = _conv(p["ktw"], "J/d/m/C", "ktw"), _conv(p["kts"], "J/d/m/C", "kts")
        rho_s, rho_w = _conv(p["rho_s"], "kg/m3", "rho_s"), _conv(p["rho_w"], "kg/m3", "rho_w")
        cp_s, cp_w = _conv(p["cp_s"], "J/kg/C", "cp_s"), _conv(p["cp_w"], "J/kg/C", "cp_w")
        if days and (np.min(ktw) < 100 or np.min(kts) < 100):
            raise ValueError(f"ktw={ktw}, kts={kts} look like W/m/K: with DAYS they are J/d/m/C (x 86400). "
                             "Pass ktw='0.6 W/m/K' (gwe-builder P1)")
        if np.min(cp_s) < 100 or np.min(cp_w) < 100:
            raise ValueError(f"cp_s={cp_s}, cp_w={cp_w} look like kJ/kg/K: pass J/kg/C, e.g. cp_s='0.85 kJ/kg/K' "
                             "(gwe-builder P4)")
        if np.min(rho_s) < 2000:
            _say(f"  NOTE rho_s = {rho_s} kg/m3: EST needs the GRAIN density (about 2650), not the bulk density (P4)")
        M.ModflowGweest(m, porosity=por, density_water=rho_w, heat_capacity_water=cp_w, density_solid=rho_s,
                        heat_capacity_solid=cp_s, save_flows=True)
        M.ModflowGweadv(m, scheme=scheme)
        M.ModflowGwecnd(m, alh=al, ath1=at, ath2=at2, atv=atv, ktw=ktw, kts=kts, xt3d_off=None if xt3d else True)
        _say(f"add_gwe {name!r}: porosity {por}, alpha_l {al} m, alpha_th {at} m, ktw {ktw:.6g} kts {kts:.6g} J/d/m/C, "
             f"rho_s {rho_s} cp_s {cp_s}, rho_w {rho_w} cp_w {cp_w}, ADV {scheme}")
    oc(m)
    (M.ModflowGwfgwt if kind == "gwt" else M.ModflowGwfgwe)(
        sim, exgtype=f"GWF6-{kind.upper()}6", exgmnamea=gwf.name, exgmnameb=name)
    sim._lean["transport"].append((gwf.name, name, kind, aux.upper()))
    return m


def cnc(model, cells, conc, pname=None):
    """Constant concentration in `cells` (GWT): a forcing that adds or removes mass even without flow; not an
    inflow concentration (use aux on the flow package for that, gwt-builder §1)."""
    pkg, cells, spd = _list_package(model, "CNC", flopy.mf6.ModflowGwtcnc, cells, [("conc", conc)], None, pname)
    _say(f"cnc {pkg.package_name.upper()}: {len(cells)} cells, C {_summ(spd)}")
    return pkg


def src(model, cells, rate, pname=None):
    """Mass source (GWT SRC), rate in mass/d per cell (+ adds mass)."""
    pkg, cells, spd = _list_package(model, "SRC", flopy.mf6.ModflowGwtsrc, cells, [("smassrate", rate)], None, pname)
    _say(f"src {pkg.package_name.upper()}: {len(cells)} cells, rate {_summ(spd)} mass/d")
    return pkg


def ctp(model, cells, temp, pname=None):
    """Constant temperature (C) in `cells` (GWE CTP)."""
    pkg, cells, spd = _list_package(model, "CTP", flopy.mf6.ModflowGwectp, cells,
                                    [("temp", _conv(temp, "C", "temp"))], None, pname)
    _say(f"ctp {pkg.package_name.upper()}: {len(cells)} cells, T {_summ(spd)} C")
    return pkg


def esl(model, cells, rate, pname=None):
    """Energy source (GWE ESL) in J/d per cell, no water added; pass "100 W" (x 86400, gwe-builder P1)."""
    pkg, cells, spd = _list_package(model, "ESL", flopy.mf6.ModflowGweesl, cells,
                                    [("senerrate", _conv(rate, "J/d", "rate"))], None, pname)
    _say(f"esl {pkg.package_name.upper()}: {len(cells)} cells, {_summ(spd)} J/d")
    return pkg


# ============================================================================ particles (PRT)
def lattice(xs, ys, z):
    """Release points [(x, y, z)] on the grid xs x ys at elevation z (z may be a function f(x, y))."""
    return [(float(x), float(y), float(z(x, y) if callable(z) else z)) for y in ys for x in xs]


def add_prt(sim, gwf, porosity, release, stop_cells, name="prt", stop_at_weak_sink=False, release_time=0.0):
    """PRT model in the same simulation (GWF6-PRT6 exchange, EMS after the GWF IMS, identical grid). release:
    [(x, y, z)] with z an ELEVATION (use mid_z(gwf, x, y, layer)); cellids come from the grid (prt-builder P4,
    P15). stop_cells: cells where particles must stop (wells, drains, creek cells; [] for none): they get
    izone 1 and PRP istopzone 1, so particles do not pass through weak sinks (P1-P3). extend_tracking is on
    (needs a steady last period). Track file: <ws>/<name>.trk.csv; read it with answer.py capture/travel.
        prt = add_prt(sim, gwf, porosity=0.3, release=lattice(xs, ys, 10.0),
                      stop_cells=package_cells(gwf, "WEL-1") + package_cells(gwf, "DRN-1"))"""
    if not hasattr(sim, "_lean"):
        sim._lean = {"transport": [], "prt": []}
    M = flopy.mf6
    g = _info(gwf)
    mg = gwf.modelgrid
    prt = M.ModflowPrt(sim, modelname=name)
    _copy_grid(gwf, prt)
    izone = np.zeros(g["shape"], int)
    stops = [] if not stop_cells else _check_cells(gwf, stop_cells, "stop_cells")
    for c in stops:
        izone[c] = 1
    M.ModflowPrtmip(prt, porosity=_layers(_conv(porosity, "", "porosity"), g["nlay"], g["shape"][1:], "porosity"),
                    izone=izone)
    rows = []
    for i, pt in enumerate(release):
        if len(pt) != 3:
            raise ValueError("release points are (x, y, z) with z an ELEVATION (mid_z(gwf, x, y, layer) helps)")
        x, y, z = map(float, pt)
        c = mg.intersect(x, y, z)
        c = tuple(int(v) for v in np.atleast_1d(c))
        if g["idomain"][c] <= 0:
            raise ValueError(f"release point {i} ({x}, {y}, {z}) is in an inactive cell")
        rows.append((i, c, x, y, z))
    kw = dict(pname="prp-1", filename=f"{name}.prp", nreleasepts=len(rows), packagedata=rows,
              exit_solve_tolerance=1e-5, extend_tracking=True)
    if release_time:
        kw.update(nreleasetimes=1, releasetimes=[(float(release_time),)])
    else:
        kw["perioddata"] = {0: ["FIRST"]}
    if stops:
        kw["istopzone"] = 1
    if stop_at_weak_sink:
        kw["stop_at_weak_sink"] = True
    M.ModflowPrtprp(prt, **kw)
    M.ModflowPrtoc(prt, budget_filerecord=f"{name}.cbc", track_filerecord=f"{name}.trk",
                   trackcsv_filerecord=f"{name}.trk.csv", track_release=True, track_exit=True,
                   track_terminate=True, saverecord=[("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    ems = M.ModflowEms(sim, filename=f"{name}.ems")
    sim.register_solution_package(ems, [name])
    M.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea=gwf.name, exgmnameb=name)
    sim._lean["prt"].append((gwf.name, name))
    _say(f"add_prt {name!r}: {len(rows)} release points, {len(stops)} stop cells (izone 1 / istopzone 1)"
         + (", stop_at_weak_sink" if stop_at_weak_sink else "") + "; extend_tracking on")
    return prt


# ============================================================================ run
_INFLOW = {"chd", "wel", "rch", "rcha", "ghb", "riv", "maw", "sfr", "lak", "uzf", "evt", "evta", "drn"}


def _aux_names(p):
    """Auxiliary variable names of a flow package (upper case)."""
    try:
        a = p.auxiliary.get_data()
    except AttributeError:
        return []
    if a is None:
        return []
    out = []
    for row in a:
        items = [row] if isinstance(row, str) else list(row)
        out += [str(x).upper() for x in items if isinstance(x, str) and str(x).upper() != "AUXILIARY"]
    return out


def _finalize(sim):
    """Write the SSM of every GWT/GWE model from the flow packages that carry its aux (if none was made)."""
    lean = getattr(sim, "_lean", {"transport": []})
    for gname, tname, kind, aux in lean["transport"]:
        gwf, m = sim.get_model(gname), sim.get_model(tname)
        if m.get_package("ssm") is not None:
            continue
        own = set()                                # flow packages handled by MWT/SFT/LKT/UZT (MWE, ...)
        for q in m.packagelist:
            if q.package_type.lower() in ("mwt", "sft", "lkt", "uzt", "mwe", "sfe", "lke", "uze"):
                try:
                    fp = q.flow_package_name.get_data()
                except AttributeError:
                    fp = None
                own.add(str(fp).upper() if fp else q.package_type.upper())
        sources, missing = [], []
        for p in gwf.packagelist:
            pt = p.package_type.lower()
            if pt not in _INFLOW or p.package_name.upper() in own:
                continue
            if aux in _aux_names(p):
                mix = "AUXMIXED" if pt in ("rch", "rcha", "evt", "evta") else "AUX"
                sources.append((p.package_name.upper(), mix, aux))
            elif pt not in ("drn", "evt", "evta"):
                missing.append(p.package_name.upper())
        cls = flopy.mf6.ModflowGwtssm if kind == "gwt" else flopy.mf6.ModflowGwessm
        cls(m, sources=sources or None, save_flows=True)
        _say(f"ssm ({tname}): sources {[s[0] for s in sources]} with aux {aux}"
             + (f"; NOTE {missing} carry no {aux}: water entering through them has {aux} = 0"
                if missing else ""))


def _num(x):
    try:
        return float(x)
    except ValueError:
        m = re.match(r"^([-+]?[\d.]+)([-+]\d{3})$", x)
        return float(f"{m.group(1)}E{m.group(2)}") if m else float("nan")


def _discrepancy(ws):
    """{model: (cumulative % of the last table, max |rate IN - OUT| as % of the peak rate IN)} from the .lst
    files. MF6's per-step PERCENT DISCREPANCY is meaningless when the flows are ~0 (e.g. after a well stops)."""
    out = {}
    for lst in Path(ws).glob("*.lst"):
        if lst.name == "mfsim.lst":
            continue
        txt = lst.read_text(errors="replace")
        ins = [(_num(a), _num(b)) for a, b in re.findall(r"TOTAL IN =\s*(\S+)\s+TOTAL IN =\s*(\S+)", txt)]
        outs = [(_num(a), _num(b)) for a, b in re.findall(r"TOTAL OUT =\s*(\S+)\s+TOTAL OUT =\s*(\S+)", txt)]
        if not ins or len(ins) != len(outs):
            continue
        peak = max(abs(r) for _, r in ins) or 1.0
        rate = max(abs(i[1] - o[1]) for i, o in zip(ins, outs)) / peak * 100.0
        ci, co = ins[-1][0], outs[-1][0]
        cum = 0.0 if ci + co == 0 else 100.0 * (ci - co) / ((ci + co) / 2.0)
        out[lst.stem] = (cum, rate)
    return out


def run(sim):
    """Write the SSM (see add_gwt), write all files, run MF6. Raises RuntimeError with the end of the MF6
    output if it does not terminate normally. Prints the largest budget discrepancy of each model."""
    _finalize(sim)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    ws = Path(sim.sim_path)
    if not ok:
        tail = "\n".join(buff[-25:])
        raise RuntimeError(f"MF6 did not terminate normally in {ws}:\n{tail}")
    disc = _discrepancy(ws)
    _say(f"run: Normal termination in {ws}; budget discrepancy (cumulative %, worst step as % of the peak flow): "
         + ", ".join(f"{k} {c:.2g} / {r:.2g}" for k, (c, r) in sorted(disc.items())))
    return sim


# ============================================================================ index
_ONE = {
    "new_sim": "simulation + TDIS; periods [(perlen d, nstp, tsmult)]",
    "add_gwf": "GWF model + its IMS",
    "dis": "structured grid; botm = bottom of each layer",
    "disv": "vertex grid from vertices / cell2d (gridgen, voronoi)",
    "uniform_axis": "cell widths of about d m over a length",
    "graded_axis": "widths refined around focus (a cell centred on it)",
    "cell_at": "0-based cellid at (x, y); layer= or z= on several layers",
    "edge": 'cells on "west" | "east" | "north" | "south" | "all"',
    "cells_where": "cells whose centre satisfies fn(x, y)",
    "mid_z": "mid-depth elevation of a layer (PRT release z)",
    "npf": "K (m/d), unconfined True/False (per layer), k33",
    "sto": "transient True/False/{kper: bool}; ss or storativity+thickness; sy",
    "ic": "initial head / concentration / temperature",
    "oc": "save every step (heads/C/T + budgets)",
    "chd": "constant head; aux={'CONCENTRATION': c} for inflow C",
    "wel": "q m3/d, q < 0 PUMPS; {kper: q} schedules; aux for injected C/T",
    "rch": "recharge m/d (RCHA array), aux allowed",
    "riv": "stage, cond (m2/d per cell), rbot",
    "ghb": "bhead, cond",
    "drn": "elev, cond (removes water only)",
    "maw": "multi-aquifer wells [dict(x, y, layers, radius, condeqn, rate, strt)]; bore head file",
    "conductance": "K * length * width / thickness",
    "package_cells": "cellids of a package (stop cells, capture)",
    "add_gwt": "GWT: MST (decay/half_life, sorption), ADV TVD, DSP, IC, OC, exchange; SSM in run()",
    "cnc": "constant concentration cells",
    "src": "mass source (mass/d)",
    "add_gwe": "GWE: EST, ADV, CND (ktw/kts '0.6 W/m/K' ok), exchange; SSM in run()",
    "ctp": "constant temperature cells",
    "esl": "energy source, J/d or '100 W'",
    "add_prt": "PRT: release [(x, y, z elev)], stop_cells get izone/istopzone",
    "lattice": "release points on a grid of x and y",
    "run": "write SSM, write, run MF6; raises with the MF6 error",
    "convert": 'units.convert("45 m3/h", "m3/d") -> float (printed with verbose=True)',
}


def _index():
    import inspect
    print("build.py: standard MODFLOW 6 models in about 20 lines. Units m and d; every number may also be a string\n"
          "with units (\"5e-5 m/s\", \"-350 gpm\", \"300 mm/yr\", \"2.6 W/m/K\"; 1 yr = 365.25 d unless build.YEAR_DAYS = 365).\n"
          "q < 0 pumps. Cellids are 0-based (layer, row, col), row 0 = NORTH: get them with cell_at / edge /\n"
          "cells_where (x from the west, y from the SOUTH edge). Physics arguments have no defaults. Every call\n"
          "prints what it built. help(build.NAME) gives the full docstring with an example.\n")
    for n in __all__:
        f = globals()[n]
        if not callable(f):
            continue
        sig = []
        for p in inspect.signature(f).parameters.values():
            if p.default is inspect.Parameter.empty:
                sig.append(p.name)
            elif p.name in ("pname", "name", "exe", "time_units", "complexity", "xorigin", "yorigin", "idomain",
                            "alpha_th2", "alpha_tv", "xt3d", "scheme", "k22", "iconvert", "auto_flow_reduce",
                            "release_time", "bulk_density", "kd", "decay", "decay_sorbed", "half_life_sorbed"):
                continue
            else:
                sig.append(f"{p.name}={p.default!r}")
        print(f"  {n}({', '.join(sig)})".ljust(58) + f" {_ONE.get(n, '')}")
    ex = __doc__[__doc__.index("Example"):].replace("<repo>", str(REPO))
    print("\n" + ex)


if __name__ == "__main__":
    _index()
