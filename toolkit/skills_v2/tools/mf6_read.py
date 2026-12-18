"""Read the right number out of MODFLOW 6 output. Tested on MF6 6.8.1 / flopy 3.11.0
(the DIS helpers also on MF6 6.6.2 / flopy 3.9.2). Tests: skills_v2/tools/test_mf6_read.py.

Coordinates: x from the west edge, y from the SOUTH edge (flopy modelgrid convention, not row order).
DIS: values between cell centres are bilinearly interpolated in each layer; dry / inactive neighbours
(|v| >= 1e29) are left out (weights renormalised), a point inside a dry / inactive cell returns its marker.
DISV: piecewise-linear on the Delaunay triangulation of the wet cell centres of the layer (exact at
centres); outside the hull of the centres, linear extrapolation from the nearest triangle.
Numbering: layer / cellid are 0-based (flopy input style); node, icell, well, reach, lake and UZF
cell numbers are 1-BASED (the numbers MF6 writes in its files, messages and OBS ids).
`ws_or_file` arguments take the simulation folder (the output file is found from the MF6 input
files: package OPTIONS `... FILEOUT`, OC, OBS) or the output file itself. `time=None` is the last
saved record, a number is the NEAREST saved time, "all" returns (times, values).

DISU: no layers; value_at/series_at/drawdown_at/icell/cellid take z= (an elevation: the nodes with
BOT <= z <= TOP), nodes= (0-based node numbers) or layer= with nodelay= (node counts per layer);
without them only a one-layer DISU grid is read (icell/cellid: the top-most node). Needs VERTICES/CELL2D.

Index: function -> returns -> sign convention
  value_at(path, grb, x, y, text, time|kstpkper, layer, z) -> head / C / T at (x, y)  (DIS, DISV, DISU)
  series_at(path, grb, x, y, text, layer, z)   -> (times, values) at (x, y)             (DIS, DISV, DISU)
  time_to_reach(path, grb, x, y, value, text)  -> first time the series at (x, y) crosses value
  drawdown_at(hds, grb, x, y, t0, t1, layer, z) -> h(t0) - h(t1), t0/t1 are kstpkper  (+ = head fell)
  icell(grb, x, y, layer, z)                   -> 1-based node (PRT icell, .lst messages, OBS ids)
  cellid(grb, x, y, layer=0, z=None)           -> 0-based (layer, row, col) on DIS, (layer, icell2d) on DISV,
                                                  (node,) on DISU (layer= there needs nodelay=, else ValueError)
  particles_ending_in(track_csv, cells)        -> number of PRT end points (ireason 3) in 1-based icells
  maw_head(ws_or_file, well=1, time)           -> WELL-BORE head (MAW head file), not the cell head of gwf.hds
  maw_flows(ws_or_file, well=1, time)          -> dict: per-connection q_conn (+ = aquifer -> well),
                                                  rate / fw_rate / constant / total_rate (MF6 sign: < 0 = water
                                                  taken out of the well, e.g. pumping), storage
  sfr_flow(ws_or_file, reach, time, to=None)   -> flow leaving a reach downstream, POSITIVE (incl. diversions;
                                                  to=m: only the flow into reach m)
  sfr_stage(ws_or_file, reach=None, time)      -> stage (m); dry reach -> nan
  sfr_leakage(ws_or_file, reach=None, time, into="stream") -> + = aquifer -> stream (gaining);
                                                  into="aquifer": + = stream -> aquifer (losing)
  lak_stage / lak_volume(ws_or_file, lake=1, time) -> stage (dry -> nan) / lake volume
  lak_exchange(ws_or_file, lake=1, time, into="lake") -> + = aquifer -> lake; into="aquifer" flips it
  uzf_recharge(ws_or_file, time | t0, t1)      -> dict of POSITIVE magnitudes: gwrch (UZF-GWRCH, recharge
                                                  to the water table), infiltration (applied finf), rejected
                                                  (incl. rejected_to_mvr: REJ-INF-TO-MVR), actual_infiltration,
                                                  uzet, gwet, gwd, net_recharge
                                                  (= gwrch - gwet - gwd), uz_storage_increase (+ = UZ gains)
  budget_term(cbc_or_lst, term, t0, t1, package) -> rate at t0 (or last), or volume / mass / energy over
                                                  [t0, t1]; + = IN column (into the model or the package);
                                                  term "RCH"/"EVT" also finds RCHA/EVTA (READASARRAYS)
  pumped_concentration(ws_or_file, package="WEL-1", time) -> flow-weighted C or T of the water EXTRACTED
                                                  by a WEL or MAW package (GWT/GWE budget; MWT/MWE output)
  time_to_threshold(times, values, threshold, direction="up") -> first crossing time (linear interp.)
  read_obs(csv, column=None)                   -> (times, values) or {column: values} from an OBS csv
  feature_temperature(ws_or_file, feature=1, time, package) -> T of an SFE reach / LKE lake / MWE well /
                                                  UZE cell (1-based) from its TEMPERATURE file (not in gwe.ucn)
  feature_energy(ws_or_file, term, feature=None, time, package) -> energy rate of a feature budget term
                                                  (e.g. STRMBD-COND, EXT-INFLOW); + = INTO the feature
  mvr_rates(ws_or_file, provider, receiver, time | t0, t1, kind="water"|"mass"|"energy")
                                               -> {(prov_pname, id1, recv_pname, id2): value}, POSITIVE =
                                                  moved provider -> receiver (ids 1-based); volume / mass /
                                                  energy over [t0, t1] with t1
  mvr_total(...)                               -> sum of mvr_rates over the selected movers
  hfb_flows(ws, time)                          -> one dict per HFB barrier: q (+ = cellid1 -> cellid2), h1,
                                                  h2, dh = h1 - h2, hydchr_eff (back-calculated), wall_drop
                                                  (HFB has no budget term; from FLOW-JA-FACE; DIS + DISV)
  read_hfb(ws, kper)                           -> the barriers of a stress period (cellids 0-based, hydchr)
  immobile_concentration(ws_or_file, time)     -> IST immobile C array (the .ucn is the MOBILE domain only)
  mass_inventory(ws, time, initial=False)      -> solute mass per compartment: mobile_aqueous, mobile_sorbed,
                                                  immobile_aqueous, immobile_sorbed, total, immobile_share
  ist_budget(ws, term, package, part, cumulative=True) -> IST table term from the .lst (+ = IN column:
                                                  STORAGE-* IN = released from immobile storage, DECAY-* OUT)
  src_expected_mass(ws, package=None)          -> {SRC pname: sum(smassrate x auxmult x perlen)} from the input
                                                  (an empty PERIOD block switches the source off)
  csub_compaction(ws_or_file, kind, time, cell) -> cumulative compaction (m) per cell, + = cell got thinner;
                                                  kind total|interbed|coarse|inelastic|elastic|zdisplacement
  land_subsidence(ws_or_file, x=None, y=None, time) -> z-displacement of layer 1 at (x, y) or its max over
                                                  the grid; + = land surface went DOWN
  interbed_compaction(ws_or_csv, icsub, time)  -> compaction of interbed icsub (1-based) from the CSUB OBS csv
  csub_storage(ws_or_cbc, time | t0, t1)       -> dict cg_elastic, ib_elastic, ib_inelastic, skeletal (their
                                                  sum = compacted volume), water_compressibility; + = water
                                                  RELEASED from storage to the aquifer
  terzaghi_u(tv), terzaghi_compaction(t, kv, ssv, b, rnb, dh) -> degree of consolidation; delay-bed
                                                  compaction (b = ONE bed, t from the head step)
  disu_layer_nodes(grb, z|layer+nodelay|nodes), disu_node_at(grb, x, y, z) -> DISU node selection (0-based)
  -- several models joined by exchanges (exchange-builder; DIS, DISV; world x, y from each .grb origin)
  sim_layout(ws)                               -> {"models": {NAME: SimModel}, "exchanges": [Exchange], "solutions"}
  value_at_sim(ws, x, y, text, time, layer, z) -> value from ALL models of the type (Delaunay on the active
                                                  centres of every model: continuous across interfaces)
  model_at(ws, x, y, layer=0, mtype="GWF6")    -> (model name, 0-based cellid) of the active cell holding (x, y)
  exchange_flows(ws, exchange=0, time)         -> dict q per row (+ = model 1 -> model 2), node1, node2, total
  -- time-series input (timeseries-builder)
  read_ts(path) / read_tas(path, ncpl)         -> {NAME: TsSeries} / TsSeries (values (ntimes, ncpl))
  step_value(series, t0, t1)                   -> value MF6 applies over the step (STEPWISE/LINEAR: time
                                                  average, LINEAREND: value at t1; x sfac)
  series_integral(series, t0, t1) = ts_volume  -> exact integral of the series (pumped volume of a rate series)
  read_ats(path), tdis_info(ws), ats_log(mfsim_lst), step_bounds(cbc), saved_times(path)
                                               -> ATS rows; TDIS periods + ATS file; ATS steps/dt/retries from
                                                  mfsim.lst; [(kper, kstp, t0, t1)] (1-based); saved times
  -- reactive transport (reactive-builder)
  sorbate(ws_or_file, time, model)             -> sorbed concentration S (M/M) from the MST sorbate file
  decay_series(ws, model, phase="both")        -> (times, dt, decay rate > 0 = mass destroyed) from the .lst
  isotherm(c, sorption, kd, sp2)               -> MF6 MST isotherm S(C): linear, freundlich, langmuir
  -- time-varying properties, array / grid packages, OBS (props-builder; DIS)
  props_in_effect(ws, kper)                    -> k, k22, k33, ss, sy, ... arrays in effect in period kper (0-based;
                                                  NPF + TVK, STO + TVS with MF6's persistence rules; k22
                                                  follows TVK k when NPF omits K22)
  grid_cells(ws, package, kper)                -> boundary cells and arrays of a READARRAYGRID package
  obs_vs_output(ws)                            -> per observation: max |csv - binary output| (head, drawdown,
                                                  flow-ja-face, package budgets)
  -- CHF channel flow / OLF overland flow (EXPERIMENTAL; need the develop MF6, $MF6_DEVELOP; delegate to
     chf-builder/tools_chf.py and olf-builder/tools_olf.py). STAGE files hold an ELEVATION, not a depth.
  chf_stage / chf_depth(ws_or_file, cell=None, time) -> stage / stage - BOTTOM (cells 1-based)
  chf_face_flow(ws, cell_from, cell_to, time)  -> flow across a face, + = from -> to
  chf_budget(ws, time)                         -> {term: (in, out)} of the CHF budget file (no exchange in it)
  chf_exchange(ws, model="gwf", into="aquifer", time="last") -> CHF-GWF exchange, + = channel -> aquifer
  olf_stage / olf_depth(ws_or_file, time, cell) -> stage / stage - land surface (BOTTOM)
  olf_outflow(ws_or_file, time, package)       -> ZDG + CDB + CHD outflow, POSITIVE = leaving the surface
  olf_exchange(ws_or_file, time, into="olf")   -> OLF-GWF exchange rate from the list file, + = aquifer -> OLF
  olf_volumes(ws_or_file)                      -> cumulative {term: IN - OUT} of the last OLF budget table
  (run MF6 repeatedly: skills_v2/tools/mf6_run.py: run_mf6, Runner, bisect_limit, ...)

Usage from a script:
    import sys; sys.path.insert(0, "<repo>/skills_v2/tools"); from mf6_read import *
    h  = value_at("ws/gwf.hds", "ws/gwf.dis.grb", x=250, y=150)                      # last saved time
    c  = value_at("ws/gwt.ucn", "ws/gwf.disv.grb", 250, 150, text="CONCENTRATION", time=365.0)
    t, v = series_at("ws/gwt.ucn", "ws/gwf.dis.grb", 250, 150, text="CONCENTRATION")
    t50 = time_to_threshold(t, v, 0.5)                                                # C/C0 = 0.5 arrival
    s  = drawdown_at("ws/gwf.hds", "ws/gwf.dis.grb", 630, 400, t0=(0, 0), t1=(59, 1))  # kstpkper pairs
    n  = particles_ending_in("ws_prt/prt.trk.csv", cells=[icell("ws/gwf/gwf.dis.grb", 1005, 1005)])
    hw = maw_head("ws", well=1)                           # bore head, needs MAW head_filerecord
    q  = sfr_leakage("ws", into="aquifer")                # total stream -> aquifer, m3/d
    r  = uzf_recharge("ws", t0=0, t1=1500)["gwrch"]       # m3 reaching the water table
    m  = budget_term("ws/trans.lst", "WEL", t0=0, t1=60, package="SSM_WEL-1")      # mass in by WEL
    cp = pumped_concentration("ws", package="WEL-1")      # C of the pumped water
    hu = value_at("ws/gwf.hds", "ws/gwf.disu.grb", 250, 150, z=5.0)                 # DISU: elevation slice
    cid = cellid("ws/gwf.disu.grb", 250, 150, z=5.0)      # DISU: (node,)
    ts = feature_temperature("ws", feature=5, package="SFE-1")                       # stream reach 5 T
    v  = mvr_total("ws", provider="WEL-1", t0=0, t1=20)   # m3 moved from WEL-1 in 20 d
    q  = sum(b["q"] for b in hfb_flows("ws"))              # flow through all barriers
    inv = mass_inventory("ws")["immobile_share"]          # IST: share of the mass in the immobile domain
    s  = land_subsidence("ws", x=5000, y=5000)            # CSUB: m, + = down
Command line:
    python mf6_read.py FILE GRB X Y [--text CONCENTRATION] [--time T] [--layer 0]
"""
from __future__ import annotations

import argparse
import math
import os
import re
import shlex
import sys
import warnings
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import flopy
import numpy as np

DRY = 1e29          # |value| >= DRY: dry / inactive / no-flow marker in MF6 binary output

__all__ = ["value_at", "series_at", "time_to_reach", "drawdown_at", "particles_ending_in", "icell",
           "cellid", "maw_head", "maw_flows", "sfr_flow", "sfr_stage", "sfr_leakage", "lak_stage",
           "lak_volume", "lak_exchange", "uzf_recharge", "budget_term", "pumped_concentration",
           "time_to_threshold", "read_obs", "feature_temperature", "feature_energy", "mvr_rates", "mvr_total",
           "hfb_flows", "read_hfb", "immobile_concentration", "mass_inventory", "ist_budget", "src_expected_mass",
           "csub_compaction", "land_subsidence", "interbed_compaction", "csub_storage", "terzaghi_u",
           "terzaghi_compaction", "disu_layer_nodes", "disu_node_at",
           # several models joined by exchanges (exchange-builder)
           "sim_layout", "value_at_sim", "model_at", "exchange_flows", "model_values",
           # time series input (timeseries-builder)
           "read_ts", "read_tas", "step_value", "series_integral", "ts_volume", "ts_value_at", "read_ats", "tdis_info",
           "ats_log", "step_bounds", "saved_times",
           # reactive transport (reactive-builder)
           "sorbate", "decay_series", "isotherm",
           # time-varying properties, array/grid packages, OBS (props-builder)
           "props_in_effect", "grid_cells", "obs_vs_output"]


# ============================================================================ grids
@lru_cache(maxsize=16)
def _grid_cached(path, mtime):
    return flopy.mf6.utils.MfGrdFile(path).modelgrid


def _grid(grb):
    p = str(grb)
    return _grid_cached(p, os.path.getmtime(p))


def _interp1(xs, vs, x):
    order = np.argsort(xs)
    return float(np.interp(x, np.asarray(xs)[order], np.asarray(vs)[order]))


def _interp1_wet(xs, vs, x, cell):
    """_interp1 over the wet (|v| < DRY) entries only; the value of `cell` if that cell itself is dry."""
    vs = np.asarray(vs)
    wet = np.abs(vs) < DRY
    if wet.all():
        return _interp1(xs, vs, x)
    if not wet[cell] or wet.sum() == 0:
        return float(vs[cell])
    return _interp1(np.asarray(xs)[wet], vs[wet], x)


def _bilinear(a2d, mg, x, y):
    """Bilinear in the cell centres. Dry / inactive neighbours (|v| >= DRY, e.g. the parent cells under an
    LGR child) are left out and the weights of the wet ones renormalised; a point inside a dry / inactive
    cell returns that cell's marker value (>= DRY). With every neighbour wet: plain bilinear."""
    xc = np.asarray(mg.xcellcenters)[0]
    yc = np.asarray(mg.ycellcenters)[:, 0]          # decreasing (row 0 = north)
    if len(yc) == 1 and len(xc) == 1:
        return float(a2d[0, 0])
    if len(yc) == 1:                                 # 1D row model: interpolate along x
        return _interp1_wet(xc, a2d[0, :], x, int(np.argmin(np.abs(xc - x))))
    if len(xc) == 1:                                 # 1D column model: interpolate along y
        return _interp1_wet(yc, a2d[:, 0], y, int(np.argmin(np.abs(yc - y))))
    if not (xc.min() - 1e-9 <= x <= xc.max() + 1e-9) or not (yc.min() - 1e-9 <= y <= yc.max() + 1e-9):
        # outside the band of cell centres: use the containing cell
        r, c = mg.intersect(x, y)
        return float(a2d[r, c])
    j = int(np.clip(np.searchsorted(xc, x) - 1, 0, len(xc) - 2))
    yi = yc[::-1]
    i_rev = int(np.clip(np.searchsorted(yi, y) - 1, 0, len(yi) - 2))
    i0, i1 = len(yc) - 1 - i_rev, len(yc) - 2 - i_rev          # rows with y below / above
    tx = (x - xc[j]) / (xc[j + 1] - xc[j])
    ty = (y - yc[i0]) / (yc[i1] - yc[i0])
    v00, v01, v10, v11 = a2d[i0, j], a2d[i0, j + 1], a2d[i1, j], a2d[i1, j + 1]
    if max(abs(v00), abs(v01), abs(v10), abs(v11)) < DRY:
        return float((1 - ty) * ((1 - tx) * v00 + tx * v01) + ty * ((1 - tx) * v10 + tx * v11))
    # some neighbour dry / inactive: the containing cell decides
    r, c = mg.intersect(x, y)
    if abs(a2d[r, c]) >= DRY:
        return float(a2d[r, c])
    w = np.array([(1 - ty) * (1 - tx), (1 - ty) * tx, ty * (1 - tx), ty * tx])
    v = np.array([v00, v01, v10, v11], float)
    wet = np.abs(v) < DRY
    sw = float(w[wet].sum())
    return float(w[wet] @ v[wet] / sw) if sw > 0 else float(a2d[r, c])


@lru_cache(maxsize=16)
def _delaunay(buf, shape):
    from scipy.spatial import Delaunay
    return Delaunay(np.frombuffer(buf).reshape(shape))


def _interp_disv(a1d, mg, x, y):
    """Value at (x, y) from one layer's (ncpl,) array (dry/inactive cells ignored). From tools_disv.interp."""
    a1d = np.asarray(a1d, float).ravel()
    xc, yc = np.ravel(mg.xcellcenters), np.ravel(mg.ycellcenters)
    wet = np.abs(a1d) < DRY
    x0, x1, y0, y1 = mg.extent
    tol = 1e-6 * max(x1 - x0, y1 - y0)
    if not (x0 - tol <= x <= x1 + tol and y0 - tol <= y <= y1 + tol):
        raise ValueError(f"({x}, {y}) is outside the grid extent {mg.extent}")
    pts = np.c_[xc[wet], yc[wet]]
    if len(pts) < 3 or np.ptp(pts[:, 0]) == 0 or np.ptp(pts[:, 1]) == 0:
        axis = 0 if np.ptp(pts[:, 0]) > 0 else 1           # 1D row/column of cells
        s = pts[:, axis]
        o = np.argsort(s)
        return float(np.interp((x, y)[axis], s[o], a1d[wet][o]))
    tri = _delaunay(np.ascontiguousarray(pts).tobytes(), pts.shape)
    simp = int(tri.find_simplex([[x, y]])[0])
    if simp < 0:
        cen = pts[tri.simplices].mean(axis=1)
        simp = int(np.argmin(np.hypot(cen[:, 0] - x, cen[:, 1] - y)))
    b = tri.transform[simp, :2] @ (np.array([x, y]) - tri.transform[simp, 2])
    w = np.r_[b, 1 - b.sum()]
    return float(w @ a1d[wet][tri.simplices[simp]])


def _at_xy(a, mg, layer, x, y):
    a = np.asarray(a)
    if mg.grid_type == "structured":
        return _bilinear(a[layer], mg, x, y)
    if mg.grid_type == "vertex":
        return _interp_disv(a.reshape(a.shape[0], -1)[layer], mg, x, y)
    raise NotImplementedError(f"grid type {mg.grid_type!r} (DISU): pass the .grb to value_at, which routes DISU")


def _file(path, text):
    return flopy.utils.HeadFile(str(path), text=text) if text != "HEAD" else flopy.utils.HeadFile(str(path))


# ============================================================================ DISU (from disu-builder/tools_disu.py)
# DISU has no layers. value_at / series_at / drawdown_at / icell / cellid choose the nodes of a
# "layer" by (in this order): nodes=array (0-based node numbers), z=elevation (every node with
# BOT <= z <= TOP: a horizontal slice that works across pinch-outs), layer=k + nodelay=[n0, n1, ...]
# (node counts per layer, e.g. Gridgen get_nodelay()), or nothing (all nodes: only when no two nodes
# overlap vertically, i.e. a one-layer grid; layer=0 is accepted there too). Interpolation is
# piecewise-linear on the Delaunay triangulation of the wet centres of the selected nodes, as on DISV.
# cellid on DISU is the 1-tuple (node,) (0-based); icell = node + 1. Point location needs
# VERTICES/CELL2D in the DISU input (disu-builder P12).
@lru_cache(maxsize=16)
def _grb_type_cached(path, mtime):
    return flopy.mf6.utils.MfGrdFile(path, verbose=False).grid_type.upper()


def _grb_type(grb):
    """'DIS', 'DISV' or 'DISU' from the binary grid file header."""
    p = str(grb)
    return _grb_type_cached(p, os.path.getmtime(p))


class DisuGrid:
    """DISU geometry from a .disu.grb file: nodes, ia/ja (0-based), top, bot, idomain, centres,
    polygons (None when the DISU input had no VERTICES/CELL2D)."""

    def __init__(self, grb):
        g = flopy.mf6.utils.MfGrdFile(str(grb), verbose=False)
        if g.grid_type != "DISU":
            raise ValueError(f"{grb} is a {g.grid_type} grid, not DISU")
        d = g._datadict
        self.nodes = int(d["NODES"])
        self.ia = np.asarray(g.ia, int)
        self.ja = np.asarray(g.ja, int)
        self.top = np.asarray(d["TOP"], float).ravel()
        self.bot = np.asarray(d["BOT"], float).ravel()
        self.idomain = np.asarray(d.get("IDOMAIN", np.ones(self.nodes)), int).ravel()
        self.has_vertices = "VERTICES" in d
        if self.has_vertices:
            nv = g._recorddict["VERTICES"][2]
            verts = np.asarray(d["VERTICES"], float).reshape(nv)
            iavert = np.asarray(d["IAVERT"], int) - 1
            javert = np.asarray(d["JAVERT"], int) - 1
            self.xc = np.asarray(d["CELLX"], float)
            self.yc = np.asarray(d["CELLY"], float)
            self.polys = [verts[javert[iavert[n]:iavert[n + 1]]] for n in range(self.nodes)]
            self.extent = (verts[:, 0].min(), verts[:, 0].max(), verts[:, 1].min(), verts[:, 1].max())
        else:
            self.xc = self.yc = self.polys = None
            self.extent = None
        self._multi = None

    @property
    def multilayer(self):
        """True if some node lies below another one (cached)."""
        if self._multi is None:
            self._multi = _disu_overlapping(self)
        return self._multi


@lru_cache(maxsize=16)
def _disu_grid_cached(path, mtime):
    return DisuGrid(path)


def disu_grid(grb):
    """Cached DisuGrid of a .disu.grb file."""
    p = str(grb)
    return _disu_grid_cached(p, os.path.getmtime(p))


def _disu_need_vertices(g, what):
    if not g.has_vertices:
        raise ValueError(f"{what}: the DISU input has no VERTICES/CELL2D, so the grb has no cell "
                         "polygons or centres. Add vertices and cell2d to ModflowGwfdisu (disu-builder P12).")


def point_in_poly(x, y, p, tol=1e-9):
    """True if (x, y) is inside or on the edge of polygon p (n, 2), either orientation."""
    p = np.asarray(p, float)
    if len(p) > 1 and np.allclose(p[0], p[-1]):
        p = p[:-1]
    x0, y0 = p[:, 0], p[:, 1]
    x1, y1 = np.roll(x0, -1), np.roll(y0, -1)
    ex, ey = x1 - x0, y1 - y0
    L2 = ex * ex + ey * ey
    t = np.clip(((x - x0) * ex + (y - y0) * ey) / np.where(L2 > 0, L2, 1), 0, 1)
    if np.any(np.hypot(x0 + t * ex - x, y0 + t * ey - y) <= tol * max(1.0, np.sqrt(L2.max()))):
        return True
    cross = ((y0 > y) != (y1 > y)) & (x < (x1 - x0) * (y - y0) / np.where(y1 != y0, y1 - y0, 1) + x0)
    return bool(np.count_nonzero(cross) % 2)


def _disu_overlapping(g):
    """True if some node lies below another one (a vertical connection exists: ranges do not overlap)."""
    for n in range(g.nodes):
        for m in g.ja[g.ia[n] + 1:g.ia[n + 1]]:
            if g.bot[n] >= g.top[m] - 1e-9 or g.bot[m] >= g.top[n] - 1e-9:
                return True
    return False


def disu_layer_nodes(grb, z=None, layer=None, nodelay=None, nodes=None):
    """0-based node numbers of one DISU 'layer': nodes= / z= / layer= + nodelay= / all nodes (one-layer grid)."""
    g = disu_grid(grb)
    if nodes is not None:
        return np.asarray(nodes, int)
    if z is not None:
        sel = np.where((g.bot <= z + 1e-9) & (g.top >= z - 1e-9) & (g.idomain > 0))[0]
        if len(sel) == 0:
            raise ValueError(f"no DISU node spans z = {z}")
        return sel
    if layer is not None and nodelay is not None:
        off = np.r_[0, np.cumsum(nodelay)]
        return np.arange(off[layer], off[layer + 1])
    if layer is not None and int(layer) != 0:
        raise ValueError(f"layer={layer} on DISU needs nodelay= (node counts per layer), or pass z= (an "
                         "elevation) or nodes=: a DISU grid has no layer index")
    if g.has_vertices and g.multilayer:
        raise ValueError("this DISU grid has several layers: pass z= (elevation), nodes= or layer= + nodelay=")
    return np.arange(g.nodes)


def disu_node_at(grb, x, y, z=None, layer=None, nodelay=None):
    """0-based DISU node containing (x, y) (and z if given; or in layer + nodelay). A point on a shared
    edge goes to the lowest node number. Without z / layer: the top-most node containing (x, y)."""
    g = disu_grid(grb)
    _disu_need_vertices(g, "node_at")
    hits = [n for n in range(g.nodes) if g.idomain[n] > 0 and point_in_poly(x, y, g.polys[n])]
    if z is not None:
        hits = [n for n in hits if g.bot[n] - 1e-9 <= z <= g.top[n] + 1e-9]
    elif layer is not None:
        sel = set(disu_layer_nodes(grb, layer=layer, nodelay=nodelay).tolist())
        hits = [n for n in hits if n in sel]
    if not hits:
        raise ValueError(f"({x}, {y}{', ' + str(z) if z is not None else ''}) is not inside any active DISU node"
                         + (f" of layer {layer}" if z is None and layer is not None else ""))
    if z is None and layer is None:
        return int(max(hits, key=lambda n: (g.top[n], -n)))
    return int(hits[0])


@lru_cache(maxsize=16)
def _delaunay_disu(buf, shape):
    from scipy.spatial import Delaunay
    return Delaunay(np.frombuffer(buf).reshape(shape))


def _interp_disu(a, grb, x, y, sel):
    """Value at (x, y) from the (nodes,) array a, using the nodes in sel (dry/inactive ignored)."""
    g = disu_grid(grb)
    _disu_need_vertices(g, "interp")
    a = np.asarray(a, float).ravel()
    sel = np.asarray(sel, int)
    sel = sel[np.abs(a[sel]) < DRY]
    x0, x1, y0, y1 = g.extent
    tol = 1e-6 * max(x1 - x0, y1 - y0)
    if not (x0 - tol <= x <= x1 + tol and y0 - tol <= y <= y1 + tol):
        raise ValueError(f"({x}, {y}) is outside the grid extent {g.extent}")
    pts = np.c_[g.xc[sel], g.yc[sel]]
    v = a[sel]
    if len(pts) < 3 or np.ptp(pts[:, 0]) == 0 or np.ptp(pts[:, 1]) == 0:
        axis = 0 if np.ptp(pts[:, 0]) > 0 else 1
        o = np.argsort(pts[:, axis])
        return float(np.interp((x, y)[axis], pts[o, axis], v[o]))
    pts = np.ascontiguousarray(pts)
    tri = _delaunay_disu(pts.tobytes(), pts.shape)
    s = int(tri.find_simplex([[x, y]])[0])
    if s < 0:
        cen = pts[tri.simplices].mean(axis=1)
        s = int(np.argmin(np.hypot(cen[:, 0] - x, cen[:, 1] - y)))
    b = tri.transform[s, :2] @ (np.array([x, y]) - tri.transform[s, 2])
    w = np.r_[b, 1 - b.sum()]
    return float(w @ v[tri.simplices[s]])


def _layer_of(grb, x, y, layer, z):
    """DIS/DISV layer index: from the elevation z if given (grid intersect), else layer (default 0)."""
    if z is not None:
        return int(np.atleast_1d(_grid(grb).intersect(x, y, z))[0])
    return 0 if layer is None else int(layer)


# ============================================================================ values at (x, y)
def _record(f, time=None, kstpkper=None):
    if kstpkper is not None:
        return f.get_data(kstpkper=kstpkper)
    if time is not None:
        times = np.array(f.get_times())
        return f.get_data(totim=float(times[np.argmin(np.abs(times - time))]))
    return f.get_data()


def value_at(path, grb, x, y, text="HEAD", time=None, kstpkper=None, layer=None, z=None, nodelay=None, nodes=None):
    """Value at (x, y) at `time` (nearest saved time) or `kstpkper`; default is the last saved record.
    DIS: bilinear between cell centres. DISV / DISU: linear on the Delaunay triangulation of wet centres.
    layer: 0-based (default 0); z: an ELEVATION, the layer (DIS/DISV) or the node slice (DISU) holding it.
    DISU: layer needs nodelay= (node counts per layer), or pass z= or nodes= (0-based node numbers)."""
    f = _file(path, text)
    a = _record(f, time, kstpkper)
    if _grb_type(grb) == "DISU":
        sel = disu_layer_nodes(grb, z=z, layer=layer, nodelay=nodelay, nodes=nodes)
        return _interp_disu(np.asarray(a).ravel(), grb, x, y, sel)
    return _at_xy(a, _grid(grb), _layer_of(grb, x, y, layer, z), x, y)


def series_at(path, grb, x, y, text="HEAD", layer=None, z=None, nodelay=None, nodes=None):
    """(times, values) at (x, y) for every saved record. Save ALL steps in OC to get a full series."""
    f = _file(path, text)
    times = np.array(f.get_times())
    if _grb_type(grb) == "DISU":
        sel = disu_layer_nodes(grb, z=z, layer=layer, nodelay=nodelay, nodes=nodes)
        return times, np.array([_interp_disu(np.asarray(f.get_data(totim=t)).ravel(), grb, x, y, sel) for t in times])
    mg = _grid(grb)
    k = _layer_of(grb, x, y, layer, z)
    vals = np.array([_at_xy(f.get_data(totim=t), mg, k, x, y) for t in times])
    return times, vals


def time_to_reach(path, grb, x, y, value, text="CONCENTRATION", layer=None, z=None):
    """First simulation time at which the series at (x, y) crosses `value` (either direction, linear
    interpolation). For a direction-aware answer use time_to_threshold(*series_at(...), value)."""
    t, v = series_at(path, grb, x, y, text, layer, z=z)
    s = np.sign(v - value)
    idx = np.where(s[1:] != s[:-1])[0]
    if len(idx) == 0:
        raise ValueError(f"value {value} not reached; series range {v.min():.4g}-{v.max():.4g}")
    k = idx[0]
    return float(t[k] + (value - v[k]) * (t[k + 1] - t[k]) / (v[k + 1] - v[k]))


def drawdown_at(hds, grb, x, y, t0, t1, layer=None, z=None, nodelay=None, nodes=None):
    """Head at kstpkper t0 minus head at kstpkper t1 at (x, y) (+ = the head fell from t0 to t1)."""
    kw = dict(layer=layer, z=z, nodelay=nodelay, nodes=nodes)
    return value_at(hds, grb, x, y, kstpkper=t0, **kw) - value_at(hds, grb, x, y, kstpkper=t1, **kw)


def particles_ending_in(track_csv, cells):
    """Number of particles whose TERMINATION record (ireason == 3) is in one of `cells` (1-based icell)."""
    import pandas as pd
    df = pd.read_csv(track_csv)
    end = df[df["ireason"] == 3]
    return int(end["icell"].isin(list(cells)).sum())


def icell(grb, x, y, layer=None, z=None, nodelay=None):
    """1-based node number (PRT icell, MF6 messages, OBS ids) of the cell containing (x, y). DIS, DISV
    and DISU (DISU: z=, or layer= + nodelay=; neither = the top-most node containing (x, y))."""
    if _grb_type(grb) == "DISU":
        return _disu_cell(grb, x, y, layer, z, nodelay) + 1
    mg = _grid(grb)
    k = _layer_of(grb, x, y, layer, z)
    if mg.grid_type == "vertex":
        ic = mg.intersect(x, y)
        return int(k * mg.ncpl + int(ic) + 1)
    r, c = mg.intersect(x, y)
    return int(k * mg.nrow * mg.ncol + r * mg.ncol + c + 1)


def cellid(grb, x, y, layer=None, z=None, nodelay=None):
    """0-based cellid for package input: (layer, row, col) on DIS, (layer, icell2d) on DISV, (node,) on DISU.
    With z (an ELEVATION, not a depth) the layer comes from the grid and `layer` is ignored.
    DISU has no layer index: layer=k needs nodelay= (else ValueError); without z / layer the top-most
    node containing (x, y). Never pass a 2-tuple (k, node) on DISU: flopy writes node k + 1 (disu-builder P10)."""
    if _grb_type(grb) == "DISU":
        return (_disu_cell(grb, x, y, layer, z, nodelay),)
    mg = _grid(grb)
    if z is not None:
        out = mg.intersect(x, y, z)
        return tuple(int(v) for v in out)
    ic = mg.intersect(x, y)
    return (0 if layer is None else int(layer), *[int(v) for v in np.atleast_1d(ic)])


def _disu_cell(grb, x, y, layer, z, nodelay):
    if z is None and layer is not None:
        if nodelay is None and not (int(layer) == 0 and not disu_grid(grb).multilayer):
            raise ValueError(f"layer={layer} on a DISU grid: DISU has no layer index. Pass z= (an elevation) or "
                             "layer= with nodelay= (node counts per layer); the cellid is the 1-tuple (node,)")
        if nodelay is None:
            layer = None
    return disu_node_at(grb, x, y, z=z, layer=layer, nodelay=nodelay)


# ============================================================================ locating output files
def _strip(line):
    return line.split("#")[0].split("!")[0].strip()


def _read_lines(path):
    try:
        with open(path, errors="replace") as fh:
            return [_strip(l) for l in fh]
    except OSError:
        return []


def _block(lines, name):
    out, inside = [], False
    for l in lines:
        u = l.upper().split()
        if not u:
            continue
        if u[0] == "BEGIN" and len(u) > 1 and u[1] == name.upper():
            inside = True
            continue
        if u[0] == "END" and len(u) > 1 and u[1] == name.upper():
            inside = False
            continue
        if inside:
            out.append(l)
    return out


def _unq(s):
    return s.strip("'\"")


def _models(ws):
    """[(mtype, mname, [(ftype, fname, pname), ...]), ...] from mfsim.nam and the model name files."""
    ws = Path(ws)
    out = []
    for l in _block(_read_lines(ws / "mfsim.nam"), "MODELS"):
        t = l.split()
        if len(t) < 3:
            continue
        mtype, nam, mname = t[0].upper(), _unq(t[1]), _unq(t[2])
        pk, count = [], {}
        for pl in _block(_read_lines(ws / nam), "PACKAGES"):
            s = pl.split()
            if len(s) < 2:
                continue
            ft = s[0].upper()
            count[ft] = count.get(ft, 0) + 1
            pn = _unq(s[2]) if len(s) > 2 else f"{ft[:-1]}-{count[ft]}"
            pk.append((ft, _unq(s[1]), pn))
        out.append((mtype, mname, pk))
    return out


def _fileout(ws, fname):
    """{KEY: path} for every `KEY FILEOUT name` / `KEY FILEIN name` line of an input file, plus
    FLOW_PACKAGE_NAME."""
    d = {}
    for l in _read_lines(Path(ws) / fname):
        t = l.split()
        if len(t) >= 3 and t[1].upper() in ("FILEOUT", "FILEIN"):
            d.setdefault(t[0].upper(), str(Path(ws) / _unq(t[2])))
        elif len(t) >= 2 and t[0].upper() == "FLOW_PACKAGE_NAME":
            d["FLOW_PACKAGE_NAME"] = _unq(t[1])
    return d


def _packages(ws, ftype, package=None, model=None):
    """[(mname, pname, fname, fileout-dict)] of every package of ftype (e.g. 'MAW6') in the simulation."""
    out = []
    for mtype, mname, pk in _models(ws):
        if model is not None and mname.upper() != str(model).upper():
            continue
        for ft, fn, pn in pk:
            if ft != ftype.upper():
                continue
            if package is not None and pn.upper() != str(package).upper():
                continue
            out.append((mname, pn, fn, _fileout(ws, fn)))
    return out


def _find(ws_or_file, ftype, key, advice, package=None, model=None):
    """Output file `key` (HEAD, BUDGET, STAGE, ...) of the one ftype package in a simulation folder."""
    p = Path(ws_or_file)
    if p.is_file():
        return p
    if not p.is_dir():
        raise FileNotFoundError(f"{p} is neither a file nor a simulation folder")
    if not (p / "mfsim.nam").exists():
        raise FileNotFoundError(f"no mfsim.nam in {p}: pass the output file itself")
    pk = _packages(p, ftype, package, model)
    name = ftype[:-1]
    if not pk:
        raise FileNotFoundError(f"no {name} package" + (f" named {package!r}" if package else "") + f" in {p}")
    if len(pk) > 1:
        raise ValueError(f"{len(pk)} {name} packages in {p} ({[x[1] for x in pk]}): pass package=<pname>")
    mname, pn, fn, fo = pk[0]
    if key not in fo:
        raise FileNotFoundError(f"{name} package {pn} ({fn}) writes no {key} file. {advice}")
    return Path(fo[key])


def _oc_file(ws, mname, key):
    for mtype, mn, pk in _models(ws):
        if mn.upper() != mname.upper():
            continue
        for ft, fn, pn in pk:
            if ft == "OC6":
                fo = _fileout(ws, fn)
                if key in fo:
                    return Path(fo[key])
    return None


def _grb_of(ws, mname=None):
    ws = Path(ws)
    for mtype, mn, pk in _models(ws):
        if mtype != "GWF6" or (mname and mn.upper() != mname.upper()):
            continue
        for ft, fn, pn in pk:
            if ft in ("DIS6", "DISV6", "DISU6"):
                g = ws / f"{fn}.grb"
                if not g.exists():
                    g = ws / f"{mn}.{ft[:-1].lower()}.grb"
                return g if g.exists() else None
    return None


# ============================================================================ OBS csv
def _obs_types(csv):
    """{COLUMN: (obstype, id...)} from the OBS input file that writes `csv` (None if not found)."""
    csv = Path(csv)
    for f in csv.parent.iterdir():
        if f.suffix == ".csv" or not f.is_file() or f.stat().st_size > 5_000_000 or "obs" not in f.name.lower():
            continue
        lines = _read_lines(f)
        inside, out = False, {}
        for l in lines:
            t = l.split()
            if not t:
                continue
            if t[0].upper() == "BEGIN" and len(t) >= 4 and t[1].upper() == "CONTINUOUS" and _unq(t[3]) == csv.name:
                inside = True
                continue
            if t[0].upper() == "END":
                inside = False
                continue
            if inside and len(t) >= 3:
                out[t[0].upper()] = (t[1].lower(), *t[2:])
        if out:
            return out
    return None


def read_obs(csv, column=None):
    """OBS csv -> (times, values) of one column (case-insensitive), or {COLUMN: values, 'time': times}.
    The values keep MF6's OBS sign (see the package functions for what each type means)."""
    import pandas as pd
    df = pd.read_csv(csv)
    cols = {c.upper(): c for c in df.columns}
    t = df[cols["TIME"]].to_numpy(float)
    if column is None:
        return {"time": t, **{c.upper(): df[c].to_numpy(float) for c in df.columns if c.upper() != "TIME"}}
    if str(column).upper() not in cols:
        raise KeyError(f"column {column!r} not in {csv}: {list(df.columns)[1:]}")
    return t, df[cols[str(column).upper()]].to_numpy(float)


def _obs_value(csv, column, time, allowed, sign=None, what=""):
    """Read an OBS column, check its obs type against `allowed`, convert its sign with sign[obstype]."""
    if column is None:
        raise ValueError(f"{csv} is an OBS csv: pass column=<obs name> (one of the csv header names)")
    t, v = read_obs(csv, column)
    types = _obs_types(csv)
    ot = types.get(str(column).upper(), (None,))[0] if types else None
    if ot is None:
        warnings.warn(f"OBS input for {csv} not found: cannot check that {column} is a {what} observation")
    elif ot not in allowed:
        raise ValueError(f"OBS column {column} is type {ot!r}, not {what} ({'/'.join(allowed)})")
    if sign and ot in sign:
        v = sign[ot] * v
    return _pick(t, v, time)


def _is_csv(p):
    return str(p).lower().endswith(".csv")


# ============================================================================ time handling
def _pick(times, vals, time):
    times = np.asarray(times, float)
    if isinstance(time, str):
        if time.lower() != "all":
            raise ValueError("time must be None, a number or 'all'")
        return times, np.asarray(vals)
    if len(times) == 0:
        raise ValueError("no saved records")
    i = len(times) - 1 if time is None else int(np.argmin(np.abs(times - float(time))))
    v = vals[i]
    return float(v) if np.ndim(v) == 0 else v


def _integrate(times, delts, rates, t0, t1, tol=1e-9):
    """Integral of step-constant rates over [t0, t1]; step k covers [times[k] - delts[k], times[k]]."""
    times, delts, rates = (np.asarray(a, float) for a in (times, delts, rates))
    t0 = 0.0 if t0 is None else float(t0)
    t1 = float(times[-1]) if t1 is None else float(t1)
    if t1 < t0:
        raise ValueError(f"t1 = {t1} < t0 = {t0}")
    start = times - delts
    ov = np.clip(np.minimum(times, t1) - np.maximum(start, t0), 0.0, None)
    covered = ov.sum()
    if covered < (t1 - t0) * (1 - tol) - 1e-12:
        raise ValueError(f"the budget is not saved for every time step in [{t0:g}, {t1:g}] (covered {covered:g}): "
                         "save BUDGET ALL in OC (saverecord=[('BUDGET', 'ALL')]) or integrate from the .lst")
    return float(np.sum(ov * rates))


# ============================================================================ budget files
def _cbc(path):
    try:
        return flopy.utils.CellBudgetFile(str(path), precision="double")
    except Exception:
        return flopy.utils.CellBudgetFile(str(path))


def _txt(b):
    return (b.decode() if isinstance(b, bytes) else str(b)).strip()


def _cbc_records(cbc, text, package=None):
    """[(totim, delt, data)] for every record `text` (and package = paknam or paknam2)."""
    ra = cbc.recordarray
    out = []
    for i, r in enumerate(ra):
        if _txt(r["text"]).upper() != text.upper():
            continue
        if package is not None and str(package).upper() not in (_txt(r["paknam"]).upper(), _txt(r["paknam2"]).upper()):
            continue
        out.append((float(r["totim"]), float(r["delt"]), cbc.get_record(i)))
    return out


def _texts(cbc):
    return sorted({_txt(t) for t in cbc.recordarray["text"]})


def _series(cbc, text, fn, package=None, required=True):
    """times, delts, [fn(data) for each record]."""
    rec = _cbc_records(cbc, text, package)
    if not rec:
        if required:
            raise KeyError(f"no {text!r} record in {cbc.filename}; records: {_texts(cbc)}")
        return None
    return (np.array([r[0] for r in rec]), np.array([r[1] for r in rec]), [fn(r[2]) for r in rec])


def _qsum(d, mask=None):
    if isinstance(d, np.ndarray) and d.dtype.names is None:     # imeth 1 full array
        return float(np.sum(d))
    q = np.asarray(d["q"], float)
    return float(q[mask].sum() if mask is not None else q.sum())


# ---------------------------------------------------------------------------- .lst budget tables
# MF6 writes 'STRESS PERIOD1000' with no space from period 1000 on (I4 field)
_HDR = re.compile(r"^\s*(.+?)\s+BUDGET FOR ENTIRE MODEL AT END OF TIME STEP\s+(\d+),\s*STRESS PERIOD\s*(\d+)")
_ROW = re.compile(r"^\s*(\S.*?)\s*=\s*(\S+)\s+(\S.*?)\s*=\s*(\S+)\s*(\S*)\s*$")
_TSUM = re.compile(r"TIME SUMMARY AT END OF TIME STEP\s+(\d+)\s+IN STRESS PERIOD\s+(\d+)")


_FORTRAN_EXP = re.compile(r"^([-+]?(?:\d+\.?\d*|\.\d+))([-+]\d{3})$")


def _num(s):
    """float of a printed budget value; also MF6's 3-digit exponent without the E (6.4601-100 = 6.4601E-100)."""
    try:
        return float(s)
    except ValueError:
        m = _FORTRAN_EXP.match(s.strip())
        return float(f"{m.group(1)}E{m.group(2)}") if m else float("nan")


@lru_cache(maxsize=8)
def _lst_parse(path, mtime):
    """{table: [(kstp, kper, [(name, pkg, dir, cum, rate)])]}, {(kstp, kper): (totim, delt)}."""
    tables, tsum = {}, {}
    unit = None
    mfsim = Path(path).parent / "mfsim.lst"
    if mfsim.exists():
        m = re.search(r"SIMULATION TIME UNIT IS\s+(\w+)", mfsim.read_text(errors="replace"))
        unit = m.group(1).upper() if m else None
    with open(path, errors="replace") as fh:
        lines = fh.readlines()
    i, n = 0, len(lines)
    while i < n:
        l = lines[i]
        m = _HDR.match(l)
        if m:
            key, kstp, kper = m.group(1).strip().upper(), int(m.group(2)), int(m.group(3))
            rows, direc = [], None
            i += 1
            while i < n and "PERCENT DISCREPANCY" not in lines[i]:
                s = lines[i].strip()
                if s.startswith("IN:"):
                    direc = "IN"
                elif s.startswith("OUT:"):
                    direc = "OUT"
                else:
                    r = _ROW.match(lines[i])
                    if r and direc and not r.group(1).upper().startswith(("TOTAL", "IN - OUT")):
                        rows.append((r.group(1).strip().upper(), r.group(5).strip().upper(), direc,
                                     _num(r.group(2)), _num(r.group(4))))
                i += 1
            tables.setdefault(key, []).append((kstp, kper, rows))
            continue
        m = _TSUM.search(l)
        if m:
            kstp, kper = int(m.group(1)), int(m.group(2))
            hdr, dl, tt = None, None, None
            for j in range(i + 1, min(i + 8, n)):
                s = lines[j].split()
                if not s:
                    continue
                # with TDIS time_units: a unit header row and "TIME STEP LENGTH v1 v2 ..." / "TOTAL TIME ...";
                # without (UNDEFINED): "TIME STEP LENGTH = v" / "TOTAL SIMULATION TIME = v" (one value)
                if hdr is None and not s[0].startswith("-") and not _re_isnum(s[0]) and "TIME" not in lines[j]:
                    hdr = [x.upper() for x in s]
                if "TIME STEP LENGTH" in lines[j]:
                    dl = [float(x) for x in lines[j].split("LENGTH", 1)[1].split() if _re_isnum(x)]
                if "TOTAL TIME" in lines[j] or "TOTAL SIMULATION TIME" in lines[j]:
                    tt = [float(x) for x in lines[j].split("TIME", 1)[1].split() if _re_isnum(x)]
            if dl and tt:
                if len(tt) == 1:
                    k = 0
                elif hdr and unit and unit in hdr and len(hdr) == len(tt):
                    k = hdr.index(unit)
                else:
                    raise ValueError(f"cannot tell the model time unit in {path}; use the budget file (.cbc)")
                tsum[(kstp, kper)] = (tt[k], dl[k])
        i += 1
    return tables, tsum


ZERO_FLOW_FRAC = 1e-3       # a budget table's imbalance is judged against at least this share of the run's flow


def judged_pct(rin, rout, ref, frac=ZERO_FLOW_FRAC):
    """Percent discrepancy of one budget table judged against the run's flow (v2.6.3): 100 |IN - OUT| /
    max((IN + OUT) / 2, frac x ref), ref = the run's peak (or mean) flow. Equal to MF6's own percent wherever the
    table carries at least frac of the run's flow; a table with ~zero flow (a recession tail, the first steps before
    a solute arrives, a steady step at rest: 1e-51 .. 1e-5 of the peak) no longer turns round-off into 66 %."""
    avg = 0.5 * (abs(rin) + abs(rout))
    den = max(avg, frac * abs(ref))
    return 0.0 if den <= 0 else 100.0 * (rin - rout) / den


_TOT = re.compile(r"TOTAL (IN|OUT) =\s*(\S+)\s+TOTAL (?:IN|OUT) =\s*(\S+)")


def lst_balance(path, frac=ZERO_FLOW_FRAC, kinds=("VOLUME", "MASS", "ENERGY")):
    """The model-level budget tables of a .lst judged against the run's flow (v2.6.3): {"kind", "n", "worst"
    (largest |judged percent|), "worst_raw" (largest |MF6 percent|), "at" (index of the worst table), "low" (tables
    carrying less than frac of the reference flow), "ref" (the larger of the peak table flow and the mean flow of the
    cumulative column over the simulated time, when the time can be read), "cum_pct" (percent of the cumulative
    column, last table)}; None when the file holds no such table. Read from the TOTAL IN / TOTAL OUT lines."""
    try:
        text = Path(path).read_text(errors="replace")
    except OSError:
        return None
    rows, key = [], None
    for blk in re.split(r"\n(?=\s*\S+ BUDGET FOR ENTIRE MODEL)", text):
        k = blk.lstrip().split(" ", 1)[0].upper()
        if k not in kinds or "BUDGET FOR ENTIRE MODEL" not in blk[:200] or (key and k != key):
            continue
        tot = {}
        for m in _TOT.finditer(blk):
            tot.setdefault(m.group(1), (_num(m.group(2)), _num(m.group(3))))
        if "IN" in tot and "OUT" in tot and all(math.isfinite(x) for v in tot.values() for x in v):
            key = key or k
            rows.append((tot["IN"][1], tot["OUT"][1], tot["IN"][0], tot["OUT"][0]))
    if not rows:
        return None
    t_end = None
    try:
        _, tsum = _lst_parse(str(path), os.path.getmtime(path))
        t_end = max((v[0] for v in tsum.values()), default=None)
    except Exception:  # noqa: BLE001   (no readable time summary: the peak alone is the reference)
        t_end = None
    peak = max(0.5 * (abs(r[0]) + abs(r[1])) for r in rows)
    mean = 0.5 * (abs(rows[-1][2]) + abs(rows[-1][3])) / t_end if t_end and t_end > 0 else 0.0
    ref = max(peak, mean)
    out = {"kind": key, "n": len(rows), "worst": 0.0, "worst_raw": 0.0, "at": None, "low": 0, "ref": ref,
           "cum_pct": judged_pct(rows[-1][2], rows[-1][3], 0.0, 0.0)}
    for i, (rin, rout, cin, cout) in enumerate(rows):
        raw = judged_pct(rin, rout, 0.0, 0.0)
        j = judged_pct(rin, rout, ref, frac)
        out["low"] += 0.5 * (abs(rin) + abs(rout)) < frac * ref
        out["worst_raw"] = max(out["worst_raw"], abs(raw))
        if out["at"] is None or abs(j) > out["worst"]:
            out["worst"], out["at"] = abs(j), i
    return out


def _re_isnum(s):
    try:
        float(s)
        return True
    except ValueError:
        return False


def _lst_series(path, term, package=None, table=None, part="net"):
    tables, tsum = _lst_parse(str(path), os.path.getmtime(path))
    if table is None:
        keys = [k for k in ("VOLUME", "MASS", "ENERGY") if k in tables]
        if not keys:
            raise KeyError(f"no model budget table in {path}; tables: {list(tables)}")
        table = keys[0]
    table = str(table).upper()
    if table not in tables:
        raise KeyError(f"no {table} budget table in {path}; tables: {list(tables)} "
                       "(print it with OC printrecord=[('BUDGET', 'ALL')])")
    T, pkg = str(term).upper(), None if package is None else str(package).upper()
    times, delts, vals, names = [], [], [], set()
    for kstp, kper, rows in tables[table]:
        if (kstp, kper) not in tsum:
            continue
        sel = [r for r in rows if r[0] == T and (pkg is None or r[1] in (pkg, "SSM_" + pkg))]
        if not sel:
            sel = [r for r in rows if r[1] == T or r[1] == "SSM_" + T]
        names |= {f"{r[0]} ({r[1]})" if r[1] else r[0] for r in rows}
        if not sel:
            continue
        rin = sum(r[4] for r in sel if r[2] == "IN")
        rout = sum(r[4] for r in sel if r[2] == "OUT")
        t, dt = tsum[(kstp, kper)]
        times.append(t)
        delts.append(dt)
        vals.append({"net": rin - rout, "in": rin, "out": rout}[part])
    if not times:
        raise KeyError(f"term {term!r}" + (f" package {package!r}" if package else "") +
                       f" not in the {table} table of {path}; terms: {sorted(names)}")
    return np.array(times), np.array(delts), np.array(vals)


def _csv_series(path, term, part="net"):
    import pandas as pd
    df = pd.read_csv(path)
    cols = {c.upper(): c for c in df.columns}
    T = str(term).upper()
    ci, co = cols.get(T + "_IN"), cols.get(T + "_OUT")
    if ci is None and co is None:
        cand = [c for c in df.columns if c.upper().startswith(T) and c.upper().endswith(("_IN", "_OUT"))]
        ci = next((c for c in cand if c.upper().endswith("_IN")), None)
        co = next((c for c in cand if c.upper().endswith("_OUT")), None)
    if ci is None and co is None:
        raise KeyError(f"term {term!r} not in {path}: {list(df.columns)}")
    t = df[cols["TIME"]].to_numpy(float)
    rin = df[ci].to_numpy(float) if ci else 0 * t
    rout = df[co].to_numpy(float) if co else 0 * t
    dt = np.diff(np.r_[0.0, t])                     # budget csv files hold every time step
    return t, dt, {"net": rin - rout, "in": rin, "out": rout}[part]


def budget_term(cbc_or_lst, term, t0=None, t1=None, package=None, node=None, part="net", table=None):
    """One budget term of a GWF, GWT or GWE model (or of a package budget file).

    Returns the RATE (L3/T, M/T or E/T) at the saved time nearest t0 (last saved time if t0 and t1
    are None), or, when t1 is given, the VOLUME / MASS / ENERGY over [t0, t1] (t0 default 0):
    rates are constant over each MF6 time step, so the integral is exact for any t0, t1 when every
    step is saved (OC BUDGET ALL); otherwise a clear error.
    Sign: + = the IN column of the MF6 budget = into the model cell (aquifer, GWT/GWE cell) for model
    budgets, into the package feature (stream, lake, well) for package budget files. So pumping
    (WEL q < 0) is negative, recharge positive. part="in" / "out" returns that column (both >= 0).
    Sources:
      .cbc / .bud  record text (e.g. "WEL", "CHD", "UZF-GWRCH", "STO-SS", "SOURCE-SINK MIX", "GWF");
                   package = pname filter (paknam or paknam2); node = 1-based node(s) filter.
                   GWT/GWE budget files lump every SSM source in ONE "SOURCE-SINK MIX" record: for one
                   package use the .lst or pumped_concentration().
      .lst         the model table (VOLUME / MASS / ENERGY) or table="LAK-1" etc.; term = name column
                   ("WEL", "CHD", "STORAGE-AQUEOUS"), package = the PACKAGE NAME column ("WEL-1",
                   "SSM_WEL-1"). Printed values have ~5 significant digits. Needs printrecord BUDGET ALL
                   for a series.
      .csv         budgetcsv_filerecord files (TERM_IN / TERM_OUT columns; every step is written).
    term "RCH" / "EVT" also finds the array packages' terms "RCHA" / "EVTA" (READASARRAYS).
    """
    alias = _BUDGET_ALIAS.get(str(term).upper())
    if alias is not None:
        try:
            return _budget_term(cbc_or_lst, term, t0, t1, package, node, part, table)
        except KeyError:
            # RCHA / EVTA (READASARRAYS) name their budget term "RCHA" / "EVTA", not "RCH" / "EVT"
            return _budget_term(cbc_or_lst, alias, t0, t1, package, node, part, table)
    return _budget_term(cbc_or_lst, term, t0, t1, package, node, part, table)


_BUDGET_ALIAS = {"RCH": "RCHA", "EVT": "EVTA"}


def _budget_term(cbc_or_lst, term, t0=None, t1=None, package=None, node=None, part="net", table=None):
    p = str(cbc_or_lst)
    if p.lower().endswith(".lst"):
        times, delts, vals = _lst_series(p, term, package, table, part)
    elif p.lower().endswith(".csv"):
        times, delts, vals = _csv_series(p, term, part)
    else:
        if str(term).upper() == "FLOW-JA-FACE":
            raise ValueError("FLOW-JA-FACE sums to zero over the model; pick a boundary or storage term")
        cbc = _cbc(p)
        T = {"SSM": "SOURCE-SINK MIX"}.get(str(term).upper(), str(term))
        if package is not None and T.upper() == "SOURCE-SINK MIX":
            raise ValueError("the GWT/GWE budget file lumps all SSM sources in one SOURCE-SINK MIX record: use "
                             "the .lst (budget_term(lst, 'WEL', package='SSM_WEL-1')) or pumped_concentration()")
        nodes = None if node is None else set(np.atleast_1d(node).astype(int).tolist())

        def f(d):
            if isinstance(d, np.ndarray) and d.dtype.names is None:
                a = np.asarray(d, float).ravel()
                if nodes is not None:
                    a = a[[n - 1 for n in nodes]]
                q = a
            else:
                q = np.asarray(d["q"], float)
                if nodes is not None:
                    q = q[np.isin(np.asarray(d["node"]), list(nodes))]
            return {"net": q.sum(), "in": q[q > 0].sum(), "out": -q[q < 0].sum()}[part]

        rec = _series(cbc, T, f, package, required=False)
        if rec is None:
            raise KeyError(f"no {T!r} record" + (f" for package {package!r}" if package else "") +
                           f" in {p}; records: {_texts(cbc)}")
        times, delts, vals = rec
        vals = np.asarray(vals, float)
    if t1 is None:
        return _pick(times, vals, t0)
    # .lst times and step lengths are printed with ~5 significant digits
    return _integrate(times, delts, vals, t0, t1, tol=1e-3 if p.lower().endswith(".lst") else 1e-9)


# ============================================================================ MAW
_MAW_ADV = ("Add head_filerecord='<model>.maw.hds' (and budget_filerecord='<model>.maw.cbc') to "
            "ModflowGwfmaw, or read the 'head' observation with maw_head(csv, column=...).")


def maw_head(ws_or_file, well=1, time=None, package=None, column=None):
    """WELL-BORE head of MAW well `well` (1-based, as in MF6 files; flopy packagedata ifno 0 = well 1).

    Not the head in gwf.hds: that is the cell head (the Thiem head at r_eq ~ 0.2 dx), higher than
    the bore head of a pumping well (maw-builder P1). Source: the MAW head file (HeadFile text HEAD,
    shape (ntimes, 1, 1, nwells)) from ModflowGwfmaw(head_filerecord=...), or an OBS csv with
    column=<name of a 'head' observation>. Inactive wells -> nan.
    """
    if _is_csv(ws_or_file):
        return _obs_value(ws_or_file, column, time, ("head",), what="MAW head")
    f = _find(ws_or_file, "MAW6", "HEAD", _MAW_ADV, package)
    h = flopy.utils.HeadFile(str(f), text="HEAD")
    a = h.get_alldata()
    a = a.reshape(a.shape[0], -1)
    w = _check_id(well, a.shape[1], "well")
    v = a[:, w - 1].astype(float)
    v[np.abs(v) >= DRY] = np.nan
    return _pick(h.get_times(), v, time)


def _check_id(n, nmax, what):
    n = int(n)
    if n < 1 or n > nmax:
        raise ValueError(f"{what} {n} does not exist: {what} numbers run 1..{nmax} (1-BASED, as MF6 writes them)")
    return n


def maw_flows(ws_or_file, well=1, time=None, package=None, grb=None):
    """Flows of MAW well `well` (1-based) from the MAW budget file (budget_filerecord).

    Returns a dict (time="all": each value is a list/array over the saved times):
      q_conn      per-connection flow, + = AQUIFER -> WELL (connection order as in connectiondata)
      node        1-based GWF node of each connection; cellid (0-based) when the grid file is found
      q_from_aquifer = sum(q_conn)
      rate        RATE term (MF6 sign: < 0 = pumped out, > 0 = injected); the DELIVERED rate, which
                  rate_scaling / head_limit can cut silently below the requested one (maw-builder P7)
      fw_rate     FW-RATE (flowing-well discharge, < 0 out), constant (CONSTANT, status constant wells,
                  < 0 out), storage (STORAGE, + = released from well-bore storage)
      total_rate  rate + fw_rate + constant (< 0 = water leaving through the well)
    The GWF budget MAW term and the .lst MAW table have the opposite sign (maw-builder P13).
    """
    f = _find(ws_or_file, "MAW6", "BUDGET", _MAW_ADV, package)
    cbc = _cbc(f)
    w = int(well)
    if w < 1:
        raise ValueError("wells are numbered from 1 (1-BASED, as MF6 writes them)")
    rec = _cbc_records(cbc, "GWF")
    if not rec:
        raise KeyError(f"no GWF record in {f}")
    if w > int(np.max(rec[0][2]["node"])):
        _check_id(w, int(np.max(rec[0][2]["node"])), "well")
    mg = None
    if grb is None and Path(ws_or_file).is_dir():
        grb = _grb_of(ws_or_file)
    if grb is not None:
        mg = _grid(grb)

    def one(term):
        r = _cbc_records(cbc, term)
        if not r:
            return np.zeros(len(rec))
        return np.array([_qsum(d, np.asarray(d["node"]) == w) for _, _, d in r])

    times = np.array([r[0] for r in rec])
    qc = [np.asarray(d["q"], float)[np.asarray(d["node"]) == w] for _, _, d in rec]
    nodes = np.asarray(rec[-1][2]["node2"])[np.asarray(rec[-1][2]["node"]) == w]
    out = {"time": times, "well": w, "q_conn": qc, "node": nodes.astype(int),
           "q_from_aquifer": np.array([q.sum() for q in qc]),
           "rate": one("RATE"), "fw_rate": one("FW-RATE"), "constant": one("CONSTANT"), "storage": one("STORAGE")}
    out["total_rate"] = out["rate"] + out["fw_rate"] + out["constant"]
    if mg is not None:
        shp = mg.shape if mg.grid_type == "structured" else (mg.nlay, mg.ncpl)
        out["cellid"] = [tuple(int(v) for v in np.unravel_index(int(n) - 1, shp)) for n in nodes]
    if isinstance(time, str):
        _pick(times, times, time)
        return out
    i = _pick(times, np.arange(len(times)), time)
    i = int(i)
    return {k: (v[i] if k in ("time", "q_conn", "q_from_aquifer", "rate", "fw_rate", "constant", "storage",
                              "total_rate") else v) for k, v in out.items()}


# ============================================================================ SFR
_SFR_ADV = ("Add budget_filerecord='<model>.sfr.cbc' and stage_filerecord='<model>.sfr.stg' to ModflowGwfsfr "
            "(or read the OBS csv with column=...).")


def sfr_flow(ws_or_file, reach, time=None, to=None, package=None, column=None):
    """Flow LEAVING reach `reach` (1-based) downstream, POSITIVE, from the SFR budget file.

    Includes every downstream connection (main stem + diversions) and, at an outlet, EXT-OUTFLOW.
    to=m: only the flow from `reach` into reach m (e.g. the main stem below a diversion).
    OBS csv (column=): 'downstream-flow', 'outflow' and 'ext-outflow' are NEGATIVE in MF6 and are
    returned negated (positive); 'upstream-flow' is positive and kept. OBS reach ids are 1-based and
    flopy does NOT convert them (sfr-builder P7).
    """
    if _is_csv(ws_or_file):
        return _obs_value(ws_or_file, column, time, ("downstream-flow", "ext-outflow", "upstream-flow", "outflow"),
                          sign={"downstream-flow": -1.0, "ext-outflow": -1.0, "outflow": -1.0}, what="SFR flow")
    f = _find(ws_or_file, "SFR6", "BUDGET", _SFR_ADV, package)
    cbc = _cbc(f)
    r = int(reach)
    ext = _cbc_records(cbc, "EXT-OUTFLOW")
    jaf = _cbc_records(cbc, "FLOW-JA-FACE")
    nre = len(ext[0][2]) if ext else int(max(np.max(d["node"]) for _, _, d in jaf))
    _check_id(r, nre, "reach")
    if to is not None:
        _check_id(to, nre, "reach")
    times = np.array([e[0] for e in (jaf or ext)])
    vals = []
    for k in range(len(times)):
        d = jaf[k][2] if jaf else None
        q = 0.0
        if d is not None and len(d):
            nd, n2, qq = np.asarray(d["node"]), np.asarray(d["node2"]), np.asarray(d["q"], float)
            m = (nd == r) & (qq < 0)
            if to is not None:
                m &= n2 == int(to)
            q -= qq[m].sum()
        if to is None and ext:
            e = ext[k][2]
            q -= float(np.asarray(e["q"], float)[np.asarray(e["node"]) == r].sum())
        vals.append(q)
    return _pick(times, np.array(vals), time)


def sfr_stage(ws_or_file, reach=None, time=None, package=None, column=None):
    """Stream stage (m) of reach `reach` (1-based), or an array over all reaches (reach=None).
    From the SFR stage file (HeadFile text STAGE). A dry reach is -1e30 in the file -> nan here
    (the OBS 'stage' of a dry reach reports rtp instead, sfr-builder P6)."""
    if _is_csv(ws_or_file):
        return _obs_value(ws_or_file, column, time, ("stage",), what="SFR stage")
    f = _find(ws_or_file, "SFR6", "STAGE", _SFR_ADV, package)
    return _stage_file(f, reach, time, "reach")


def _stage_file(f, idx, time, what):
    h = flopy.utils.HeadFile(str(f), text="STAGE")
    a = h.get_alldata().astype(float)
    a = a.reshape(a.shape[0], -1)
    a[np.abs(a) >= DRY] = np.nan
    if idx is not None:
        a = a[:, _check_id(idx, a.shape[1], what) - 1]
    return _pick(h.get_times(), a, time)


def sfr_leakage(ws_or_file, reach=None, time=None, into="stream", package=None, column=None):
    """Stream-aquifer exchange from the SFR budget file (GWF term), per reach or summed.

    into="stream" (default): + = water moves from the AQUIFER INTO THE STREAM (gaining reach),
                             - = the stream loses water to the aquifer. (= SFR budget GWF sign)
    into="aquifer":          + = from the STREAM INTO THE AQUIFER (losing), (= GWF model budget SFR sign)
    reach: None = sum over all reaches, an int (1-based) = that reach, "each" = array per reach.
    OBS csv (column=): the 'sfr' observation is + = stream LOSES; it is converted to `into`.
    (sfr-builder P8: three conventions for the same number.)
    """
    s = _into(into, ("stream", "aquifer"))
    if _is_csv(ws_or_file):
        return s * _obs_value(ws_or_file, column, time, ("sfr",), sign={"sfr": -1.0}, what="SFR leakage")
    f = _find(ws_or_file, "SFR6", "BUDGET", _SFR_ADV, package)
    cbc = _cbc(f)
    rec = _cbc_records(cbc, "GWF")
    if not rec:
        raise KeyError(f"no GWF record in {f}")
    ext = _cbc_records(cbc, "EXT-OUTFLOW")
    nre = len(ext[0][2]) if ext else int(max(np.max(d["node"]) for _, _, d in rec))
    times = np.array([r[0] for r in rec])
    vals = []
    for _, _, d in rec:
        per = np.zeros(nre)
        np.add.at(per, np.asarray(d["node"]) - 1, np.asarray(d["q"], float))
        if reach is None:
            vals.append(per.sum())
        elif isinstance(reach, str) and reach.lower() == "each":
            vals.append(per)
        else:
            vals.append(per[_check_id(reach, nre, "reach") - 1])
    return _pick(times, s * np.array(vals), time)


def _into(into, allowed):
    if into not in allowed:
        raise ValueError(f"into must be one of {allowed}")
    return 1.0 if into == allowed[0] else -1.0


# ============================================================================ LAK
_LAK_ADV = ("Add stage_filerecord='<model>.lak.stg' and budget_filerecord='<model>.lak.bud' to ModflowGwflak "
            "(or read the OBS csv with column=...).")


def lak_stage(ws_or_file, lake=1, time=None, package=None, column=None):
    """Lake stage (m) of lake `lake` (1-based). NOT in the head file (lake cells are 1e30 there, lak-builder P8).
    From the LAK stage file (HeadFile text STAGE); a dry lake (-1e30 in the file) -> nan (the OBS
    'stage' of a dry lake reports the lake bottom instead). lake=None -> array over lakes."""
    if _is_csv(ws_or_file):
        return _obs_value(ws_or_file, column, time, ("stage",), what="LAK stage")
    f = _find(ws_or_file, "LAK6", "STAGE", _LAK_ADV, package)
    return _stage_file(f, lake, time, "lake")


def lak_volume(ws_or_file, lake=1, time=None, package=None, column=None):
    """Lake volume (L3) of lake `lake` (1-based) at the end of the step: the VOLUME column of the
    STORAGE record of the LAK budget file, or the OBS 'volume' column."""
    if _is_csv(ws_or_file):
        return _obs_value(ws_or_file, column, time, ("volume",), what="LAK volume")
    f = _find(ws_or_file, "LAK6", "BUDGET", _LAK_ADV, package)
    rec = _cbc_records(_cbc(f), "STORAGE")
    if not rec:
        raise KeyError(f"no STORAGE record in {f}")
    L = _check_id(lake, len(rec[0][2]), "lake")
    times = np.array([r[0] for r in rec])
    vals = np.array([float(np.asarray(d["VOLUME"])[np.asarray(d["node"]) == L].sum()) for _, _, d in rec])
    return _pick(times, vals, time)


def lak_exchange(ws_or_file, lake=1, time=None, into="lake", per_connection=False, package=None, column=None):
    """Lake-aquifer exchange of lake `lake` (1-based) from the LAK budget file (GWF term).

    into="lake" (default): + = AQUIFER -> LAKE (lake gains), - = the lake leaks to the aquifer.
                           (= LAK budget-file GWF sign)
    into="aquifer":        + = LAKE -> AQUIFER (= GWF model budget LAK term and OBS 'lak' sign)
    per_connection=True: (gwf_nodes 1-based, q) arrays instead of the sum.
    OBS csv (column=): the 'lak' observation (+ = lake -> aquifer) is converted to `into`.
    """
    s = _into(into, ("lake", "aquifer"))
    if _is_csv(ws_or_file):
        return s * _obs_value(ws_or_file, column, time, ("lak",), sign={"lak": -1.0}, what="LAK exchange")
    f = _find(ws_or_file, "LAK6", "BUDGET", _LAK_ADV, package)
    rec = _cbc_records(_cbc(f), "GWF")
    if not rec:
        raise KeyError(f"no GWF record in {f}")
    L = int(lake)
    _check_id(L, int(max(np.max(d["node"]) for _, _, d in rec)), "lake")
    times = np.array([r[0] for r in rec])
    if per_connection:
        vals = [(np.asarray(d["node2"])[np.asarray(d["node"]) == L].astype(int),
                 s * np.asarray(d["q"], float)[np.asarray(d["node"]) == L]) for _, _, d in rec]
        if isinstance(time, str):
            return times, vals
        return vals[int(_pick(times, np.arange(len(times)), time))]
    vals = np.array([_qsum(d, np.asarray(d["node"]) == L) for _, _, d in rec])
    return _pick(times, s * vals, time)


# ============================================================================ UZF
_UZF_ADV = "Add budget_filerecord='<model>.uzf.cbc' to ModflowGwfuzf and save_flows=True + OC BUDGET."


def uzf_recharge(ws_or_file, time=None, t0=None, t1=None, cells=None, package=None, gwf_cbc=None):
    """Unsaturated-zone water balance terms, all POSITIVE magnitudes (L3/T, or L3 over [t0, t1] if t1):

      gwrch                recharge reaching the WATER TABLE (GWF budget UZF-GWRCH; = -UZF budget GWF)
                           <- this is "recharge", NOT the infiltration (uzf-builder P15)
      infiltration         applied infiltration finf x area (UZF INFILTRATION)
      rejected             ALL rejected infiltration (-REJ-INF - REJ-INF-TO-MVR)
      rejected_to_mvr      the part of it that MVR moves (-REJ-INF-TO-MVR); the rest leaves the model
      actual_infiltration  infiltration - rejected
      uzet                 ET from the unsaturated zone (-UZET, UZF budget only)
      gwet                 ET from the water table (-UZF-GWET, GWF budget only; 0 if not simulated)
      gwd                  groundwater discharge to land surface (-UZF-GWD, GWF budget; simulate_gwseep)
      net_recharge         gwrch - gwet - gwd
      uz_storage_increase  water added to unsaturated-zone storage (-UZF STORAGE)

    ws_or_file: simulation folder, or the UZF budget file (then gwf_cbc= gives the GWF budget for
    gwet/gwd; without it gwrch comes from the UZF budget GWF term and gwet/gwd are nan).
    cells: 1-based UZF cell numbers (ifno + 1) to include; default all.
    time=None/number/"all" as elsewhere; t1 given -> volumes integrated over [t0 (default 0), t1].
    """
    p = Path(ws_or_file)
    if p.is_dir():
        uf = _find(p, "UZF6", "BUDGET", _UZF_ADV, package)
        pk = _packages(p, "UZF6", package)
        mname, pname = pk[0][0], pk[0][1]
        gf = _oc_file(p, mname, "BUDGET") if gwf_cbc is None else Path(gwf_cbc)
    else:
        uf, gf, pname = p, (Path(gwf_cbc) if gwf_cbc else None), package
    ucb = _cbc(uf)
    sel = None if cells is None else np.atleast_1d(cells).astype(int)

    def uzf_term(text):
        def fn(d):
            m = None if sel is None else np.isin(np.asarray(d["node"]), sel)
            return _qsum(d, m)
        return _series(ucb, text, fn, required=False)

    def gwf_term(text):
        if gf is None:
            return None

        def fn(d):
            m = None if sel is None else np.isin(np.asarray(d["node2"]), sel)
            return _qsum(d, m)
        return _series(_cbc(gf), text, fn, package=pname, required=False)

    base = uzf_term("INFILTRATION")
    if base is None:
        raise KeyError(f"no INFILTRATION record in {uf}; records: {_texts(ucb)}")
    times, delts = base[0], base[1]
    nt = len(times)

    def arr(s, sign):
        if s is None:
            return np.zeros(nt)
        if len(s[0]) != nt or not np.allclose(s[0], times):
            raise ValueError("UZF and GWF budgets are saved at different times; save BUDGET ALL in OC")
        return sign * np.asarray(s[2], float)

    g = gwf_term("UZF-GWRCH")
    out = {"infiltration": arr(base, 1.0), "rejected_to_mvr": arr(uzf_term("REJ-INF-TO-MVR"), -1.0),
           "uzet": arr(uzf_term("UZET"), -1.0), "uz_storage_increase": arr(uzf_term("STORAGE"), -1.0)}
    # rejected infiltration that MVR moves is booked as REJ-INF-TO-MVR, not REJ-INF
    out["rejected"] = arr(uzf_term("REJ-INF"), -1.0) + out["rejected_to_mvr"]
    out["gwrch"] = arr(g, 1.0) if g is not None else arr(uzf_term("GWF"), -1.0)
    if gf is None:
        out["gwet"] = np.full(nt, np.nan)
        out["gwd"] = np.full(nt, np.nan)
    else:
        out["gwet"] = arr(gwf_term("UZF-GWET"), -1.0)
        out["gwd"] = arr(gwf_term("UZF-GWD"), -1.0)
    out["actual_infiltration"] = out["infiltration"] - out["rejected"]
    out["net_recharge"] = out["gwrch"] - out["gwet"] - out["gwd"]
    if t1 is not None:
        res = {k: _integrate(times, delts, v, t0, t1) for k, v in out.items()}
        res.update(t0=0.0 if t0 is None else float(t0), t1=float(t1))
        return res
    if isinstance(time, str):
        _pick(times, times, time)
        return {"time": times, **out}
    i = int(_pick(times, np.arange(nt), time))
    return {"time": float(times[i]), **{k: float(v[i]) for k, v in out.items()}}


# ============================================================================ pumped concentration
def _transport_setup(ws, model):
    ms = _models(ws)
    tr = [(mt, mn, pk) for mt, mn, pk in ms if mt in ("GWT6", "GWE6")]
    if model is not None:
        tr = [x for x in tr if x[1].upper() == str(model).upper()]
    if not tr:
        raise FileNotFoundError(f"no GWT/GWE model" + (f" named {model!r}" if model else "") + f" in {ws}")
    if len(tr) > 1:
        raise ValueError(f"several transport models in {ws} ({[x[1] for x in tr]}): pass model=<name>")
    mt, mn, pk = tr[0]
    tcbc = _oc_file(ws, mn, "BUDGET")
    fcbc = None
    gwf = [x for x in ms if x[0] == "GWF6"]
    for ft, fn, pn in pk:
        if ft == "FMI6":
            for l in _read_lines(Path(ws) / fn):
                t = l.split()
                if len(t) >= 3 and t[0].upper() == "GWFBUDGET":
                    fcbc = Path(ws) / _unq(t[2])
    if fcbc is None and len(gwf) == 1:
        fcbc = _oc_file(ws, gwf[0][1], "BUDGET")
    rhow = cpw = None
    if mt == "GWE6":
        for ft, fn, pn in pk:
            if ft == "EST6":
                for l in _block(_read_lines(Path(ws) / fn), "OPTIONS"):
                    t = l.split()
                    if len(t) >= 2 and t[0].upper() == "DENSITY_WATER":
                        rhow = float(t[1])
                    if len(t) >= 2 and t[0].upper() == "HEAT_CAPACITY_WATER":
                        cpw = float(t[1])
    return mt, mn, pk, tcbc, fcbc, rhow, cpw


def pumped_concentration(ws_or_file, package="WEL-1", time=None, well=None, model=None, flow_cbc=None,
                         rhow=None, cpw=None, kind=None):
    """Flow-weighted concentration (GWT) or temperature (GWE) of the water EXTRACTED by the WEL or MAW
    package `package` (pname) at `time` (nearest saved budget time; default last).

    C_pumped = sum(mass rate out) / sum(volume rate out) over the package entries that extract water
    (q < 0). Outflow leaves at the cell (or well) concentration, so for one WEL cell this equals the
    cell C. GWE: T = energy rate / (volume rate * rhow * cpw); rhow, cpw from the EST file (MF6
    defaults 1000, 4184).
    Sources, in this order:
      MWT / MWE package on this MAW (flow_package_name = package): its concentration/temperature
        file (CONCENTRATION|TEMPERATURE FILEOUT) weighted by the MAW RATE of extracting wells; else
        its budget RATE (mass) / the MAW budget RATE (volume).
      otherwise the GWT/GWE budget file (SOURCE-SINK MIX, which lumps every SSM package in one record:
        it is split by aligning it with the GWF budget records of the same time) / the GWF budget q.
    Needs OC BUDGET saved in both models at the same time (or steady flow).
    well: 1-based entry number within a WEL package (node2 in the budget) or MAW well number.
    ws_or_file: simulation folder, or the GWT/GWE budget file together with flow_cbc=.
    """
    p = Path(ws_or_file)
    mwt = None
    if p.is_dir():
        mt, mn, pk, tcbc, fcbc, rw, cw = _transport_setup(p, model)
        fcbc = Path(flow_cbc) if flow_cbc else fcbc
        kind = kind or ("gwe" if mt == "GWE6" else "gwt")
        rhow = rhow if rhow is not None else rw
        cpw = cpw if cpw is not None else cw
        for ft, fn, pn in pk:
            if ft in ("MWT6", "MWE6"):
                fo = _fileout(p, fn)
                if fo.get("FLOW_PACKAGE_NAME", pn).upper() == str(package).upper():
                    mwt = (pn, fo)
    else:
        tcbc, fcbc = p, (Path(flow_cbc) if flow_cbc else None)
    if kind is None:
        kind = "gwe" if any("CELLBLK" in _txt(t).upper() for t in _cbc(tcbc).recordarray["text"]) else "gwt"
    scale = 1.0
    if kind == "gwe":
        scale = (1000.0 if rhow is None else rhow) * (4184.0 if cpw is None else cpw)

    if mwt is not None:
        return _pumped_apt(p, package, mwt, time, well, kind, scale)
    if tcbc is None or not Path(tcbc).exists():
        raise FileNotFoundError("no GWT/GWE budget file: save BUDGET in the transport OC")
    if fcbc is None or not Path(fcbc).exists():
        raise FileNotFoundError("no GWF budget file: pass flow_cbc=<gwf .cbc>")
    tc = _cbc(tcbc)
    ssm_all = _cbc_records(tc, "SOURCE-SINK MIX")
    if not ssm_all:
        raise KeyError(f"no SOURCE-SINK MIX record in {tcbc} (is an SSM package present and save_flows on?)")
    tt = np.array([r[0] for r in ssm_all])
    k = len(tt) - 1 if time is None else int(np.argmin(np.abs(tt - float(time))))
    t_sel, ssm = tt[k], ssm_all[k][2]

    fc = _cbc(fcbc)
    ra = fc.recordarray
    ftimes = np.unique(ra["totim"])
    tf = ftimes[np.argmin(np.abs(ftimes - t_sel))]
    if abs(tf - t_sel) > 1e-6 * max(1.0, abs(t_sel)):
        warnings.warn(f"GWF budget has no record at t = {t_sel:g}; using t = {tf:g} (valid only for steady flow)")
    recs = []
    for i in np.where(np.isclose(ra["totim"], tf))[0]:
        r = ra[i]
        tx = _txt(r["text"]).upper()
        if r["imeth"] != 6 or tx.startswith("DATA-") or tx == "FLOW-JA-FACE":
            continue
        recs.append((_txt(r["paknam2"]).upper(), fc.get_record(int(i))))
    pos, seg = 0, {}
    snode = np.asarray(ssm["node"])
    for pn, d in recs:
        n = len(d)
        if n and pos + n <= len(snode) and np.array_equal(snode[pos:pos + n], np.asarray(d["node"])):
            seg.setdefault(pn, []).append((d, ssm[pos:pos + n]))
            pos += n
    if pos != len(snode):
        raise RuntimeError("could not align the SOURCE-SINK MIX record with the GWF budget packages; "
                           "use the .lst (SSM_<pname> rows) instead")
    if str(package).upper() not in seg:
        raise KeyError(f"package {package!r} has no SSM entries at t = {t_sel:g}; packages: {sorted(seg)}"
                       + ("  (an MWT/MWE on this MAW takes it out of SSM: pass the simulation folder)"
                          if "MAW" in str(package).upper() else ""))
    q = np.concatenate([np.asarray(d["q"], float) for d, _ in seg[str(package).upper()]])
    m = np.concatenate([np.asarray(s["q"], float) for _, s in seg[str(package).upper()]])
    idx = np.concatenate([np.asarray(d["node2"]) for d, _ in seg[str(package).upper()]])
    sel = q < 0
    if well is not None:
        sel &= idx == int(well)
    if not sel.any():
        raise ValueError(f"{package} extracts no water at t = {t_sel:g}" + (f" (well {well})" if well else ""))
    return float(m[sel].sum() / q[sel].sum() / scale)


def _pumped_apt(ws, package, mwt, time, well, kind, scale):
    pn, fo = mwt
    maw = _packages(ws, "MAW6", package)
    if not maw or "BUDGET" not in maw[0][3]:
        raise FileNotFoundError(f"the MAW package {package} needs budget_filerecord to weight the wells")
    mcb = _cbc(maw[0][3]["BUDGET"])
    rate = {}
    for term in ("RATE", "FW-RATE", "CONSTANT"):
        for t, _, d in _cbc_records(mcb, term):
            a = rate.setdefault(t, {})
            for n, qq in zip(np.asarray(d["node"]), np.asarray(d["q"], float)):
                a[int(n)] = a.get(int(n), 0.0) + qq
    rt = np.array(sorted(rate))
    key = "TEMPERATURE" if kind == "gwe" else "CONCENTRATION"
    if key in fo:
        h = flopy.utils.HeadFile(fo[key], text=key)
        ct = np.array(h.get_times())
        k = len(ct) - 1 if time is None else int(np.argmin(np.abs(ct - float(time))))
        c = np.asarray(h.get_data(totim=ct[k]), float).ravel()
        tsel = ct[k]
        conc = {i + 1: c[i] for i in range(len(c))}
        factor = 1.0
    elif "BUDGET" in fo:
        rec = _cbc_records(_cbc(fo["BUDGET"]), "RATE")
        ct = np.array([r[0] for r in rec])
        k = len(ct) - 1 if time is None else int(np.argmin(np.abs(ct - float(time))))
        tsel, d = ct[k], rec[k][2]
        conc = {int(n): mq for n, mq in zip(np.asarray(d["node"]), np.asarray(d["q"], float))}
        factor = None
    else:
        raise FileNotFoundError(f"{pn} writes neither a {key.lower()} file nor a budget file")
    q = rate[rt[np.argmin(np.abs(rt - tsel))]]
    wells = [w for w, qq in q.items() if qq < 0 and (well is None or w == int(well))]
    if not wells:
        raise ValueError(f"{package} extracts no water at t = {tsel:g}" + (f" (well {well})" if well else ""))
    if factor is None:                              # budget: mass rate / volume rate
        return float(sum(conc[w] for w in wells) / sum(q[w] for w in wells) / scale)
    return float(sum(conc[w] * q[w] for w in wells) / sum(q[w] for w in wells))


# ============================================================================ MVR / MVT / MVE (from mvr-builder/tools_mvr.py)
# The MVR budget file has one MOVER-FLOW record per provider x receiver PACKAGE pair per step, mostly
# empty; flopy get_data(text="MOVER-FLOW")[-1] is the last pair (often empty: reads 0 moved,
# mvr-builder P8). mvr_rates reads every record of the step.
_MVR_KIND = {"water": ("GWF6", "MVR6", "MOVER-FLOW", -1.0), "mass": ("GWT6", "MVT6", "MVT-FLOW", 1.0),
             "energy": ("GWE6", "MVE6", "MVE-FLOW", 1.0)}


def _tok_block(path, name):
    """Token rows (quotes stripped) of every 'BEGIN name' block of a file."""
    return [[_unq(x) for x in l.split()] for l in _block(_read_lines(path), name)]


def _mvr_budget_file(ws, kind, model=None):
    mtype, ftype, _, _ = _MVR_KIND[kind]
    found = []
    for r in _tok_block(Path(ws) / "mfsim.nam", "MODELS"):
        if len(r) < 2 or r[0].upper() != mtype:
            continue
        mname = r[2] if len(r) > 2 else Path(r[1]).stem
        if model is not None and mname.upper() != str(model).upper():
            continue
        for p in _tok_block(Path(ws) / r[1], "PACKAGES"):
            if p[0].upper() == ftype:
                for o in _tok_block(Path(ws) / p[1], "OPTIONS"):
                    if len(o) >= 3 and o[0].upper() == "BUDGET" and o[1].upper() == "FILEOUT":
                        found.append(Path(ws) / o[2])
                        break
                else:
                    raise FileNotFoundError(f"{ftype[:-1]} package {p[1]} writes no budget file: add "
                                            f"budget_filerecord='<model>.{ftype[:-1].lower()}.bud'")
    if not found:
        raise FileNotFoundError(f"no {ftype[:-1]} package in a {mtype[:-1]} model of {ws}")
    if len(found) > 1:
        raise ValueError(f"{len(found)} {ftype[:-1]} budget files in {ws}: pass model=<name> or the file")
    return found[0]


def _mvr_match(flt, pname, idn):
    if flt is None:
        return True
    if isinstance(flt, (tuple, list)):
        return pname == str(flt[0]).upper() and idn == int(flt[1])
    return pname == str(flt).upper()


def _mvr_series(path, text, sign, provider, receiver):
    cb = _cbc(path)
    steps, data = {}, {}
    for i, r in enumerate(cb.recordarray):
        if _txt(r["text"]).upper() != text:
            continue
        key = (int(r["kper"]), int(r["kstp"]))
        steps[key] = (float(r["totim"]), float(r["delt"]))
        d = data.setdefault(key, {})
        p1, p2 = _txt(r["paknam"]).upper(), _txt(r["paknam2"]).upper()
        for n1, n2, q in cb.get_record(i):
            if _mvr_match(provider, p1, int(n1)) and _mvr_match(receiver, p2, int(n2)):
                k = (p1, int(n1), p2, int(n2))
                d[k] = d.get(k, 0.0) + sign * float(q)
    if not steps:
        raise KeyError(f"no {text} record in {path}")
    order = sorted(steps, key=lambda k: steps[k][0])
    times = np.array([steps[k][0] for k in order])
    delts = np.array([steps[k][1] for k in order])
    keys = sorted({k for d in data.values() for k in d})
    vals = {k: np.array([data.get(s, {}).get(k, 0.0) for s in order]) for k in keys}
    return times, delts, vals


def mvr_rates(ws_or_file, provider=None, receiver=None, time=None, t0=None, t1=None, kind="water", model=None):
    """Moved rate per mover {(provider_pname, id1, receiver_pname, id2): value}, POSITIVE = provider -> receiver.

    kind="water": L3/T from the GWF MVR budget file (MOVER-FLOW, stored NEGATIVE by MF6, negated here);
    kind="mass" / "energy": from the MVT / MVE budget file (MVT-FLOW / MVE-FLOW, stored positive).
    ids are 1-BASED (MF6 numbers): provider id = WEL/DRN list row, MAW well, UZF cell, SFR reach, LAK
    OUTLET; receiver id = SFR reach, LAK lake, MAW well, UZF cell. provider / receiver filter: a pname
    ("WEL-1") or (pname, id). time=None last step, number = nearest saved time, "all" -> (times, {key:
    array}); t1 given -> the VOLUME / MASS / ENERGY moved over [t0 (default 0), t1] (MVR writes every step).
    """
    if kind not in _MVR_KIND:
        raise ValueError(f"kind must be one of {list(_MVR_KIND)}")
    _, _, text, sign = _MVR_KIND[kind]
    p = Path(ws_or_file)
    path = p if p.is_file() else _mvr_budget_file(p, kind, model)
    times, delts, vals = _mvr_series(path, text, sign, provider, receiver)
    if not vals:
        raise KeyError(f"no mover matches provider={provider!r} receiver={receiver!r} in {path}")
    if t1 is not None:
        t0 = 0.0 if t0 is None else float(t0)
        start = times - delts
        ov = np.clip(np.minimum(times, float(t1)) - np.maximum(start, t0), 0.0, None)
        if ov.sum() < (float(t1) - t0) * (1 - 1e-9) - 1e-12:
            raise ValueError(f"the mover budget does not cover [{t0:g}, {t1:g}]")
        return {k: float(np.sum(ov * v)) for k, v in vals.items()}
    if isinstance(time, str):
        if time.lower() != "all":
            raise ValueError("time must be None, a number or 'all'")
        return times, vals
    i = len(times) - 1 if time is None else int(np.argmin(np.abs(times - float(time))))
    return {k: float(v[i]) for k, v in vals.items()}


def mvr_total(ws_or_file, provider=None, receiver=None, time=None, t0=None, t1=None, kind="water", model=None):
    """Sum of mvr_rates(...) over the selected movers (float; with time='all' -> (times, array))."""
    r = mvr_rates(ws_or_file, provider, receiver, time, t0, t1, kind, model)
    if isinstance(r, tuple):
        return r[0], np.sum(list(r[1].values()), axis=0)
    return float(sum(r.values()))


# ============================================================================ GWE feature packages (from gwe-adv-builder)
_GWE_FEATURES = ("SFE6", "LKE6", "MWE6", "UZE6")


def _rows_re(text, name):
    out = []
    for m in re.finditer(rf"^\s*BEGIN\s+{name}\b[^\n]*\n(.*?)^\s*END\s+{name}\b", text, re.S | re.I | re.M):
        out += [re.split(r"[#!]", l, 1)[0].split() for l in m.group(1).splitlines() if re.split(r"[#!]", l, 1)[0].strip()]
    return out


def _gwe_feature_pkg(ws, package=None, model=None):
    """(ftype, pname, flow_pname, {TEMPERATURE: path, BUDGET: path}) of the selected SFE/LKE/MWE/UZE package."""
    ws = Path(ws)
    gwes = [r for r in _rows_re((ws / "mfsim.nam").read_text(), "models") if r[0].upper() == "GWE6"]
    if model is not None:
        gwes = [r for r in gwes if (r[2] if len(r) > 2 else Path(r[1]).stem).upper() == str(model).upper()]
    if not gwes:
        raise FileNotFoundError(f"no GWE model{' ' + repr(model) if model else ''} in {ws}/mfsim.nam")
    if len(gwes) > 1:
        raise ValueError("several GWE models: pass model=<name>")
    cand, count = [], {}
    for r in _rows_re((ws / gwes[0][1]).read_text(), "packages"):
        ft = r[0].upper()
        count[ft] = count.get(ft, 0) + 1
        if ft not in _GWE_FEATURES:
            continue
        pn = (r[2] if len(r) > 2 else f"{ft[:-1]}-{count[ft]}").strip("'\"").upper()
        txt = (ws / r[1]).read_text()
        opts = _rows_re(txt, "options")
        fpn = next((o[1].strip("'\"").upper() for o in opts if o[0].upper() == "FLOW_PACKAGE_NAME" and len(o) > 1), pn)
        files = {o[0].upper(): ws / o[2].strip("'\"") for o in opts if len(o) >= 3 and o[1].upper() == "FILEOUT"}
        cand.append((ft, pn, fpn, files))
    if package is not None:
        cand = [c for c in cand if str(package).upper() in (c[1], c[2])]
    if not cand:
        raise KeyError(f"no SFE/LKE/MWE/UZE package{' ' + repr(package) if package else ''} in the GWE model")
    if len(cand) > 1:
        raise ValueError(f"several advanced GWE packages {[c[1] for c in cand]}: pass package=<pname>")
    return cand[0]


def _nearest(times, time):
    times = np.asarray(times, float)
    return len(times) - 1 if time is None else int(np.argmin(np.abs(times - float(time))))


def feature_temperature(ws_or_file, feature=1, time=None, package=None, model=None):
    """Temperature of reach / lake / well / UZF cell `feature` (1-based) from the SFE/LKE/MWE/UZE
    TEMPERATURE FILEOUT file. NOT in gwe.ucn (gwe-adv-builder P5), except UZE, which equals its host cell.
    package: the GWE pname (SFE-1) or the flow pname it is tied to (SFR-1); default the only feature package."""
    p = Path(ws_or_file)
    if p.is_dir():
        ft, pn, fpn, files = _gwe_feature_pkg(p, package, model)
        if "TEMPERATURE" not in files:
            raise FileNotFoundError(f"{pn} has no TEMPERATURE FILEOUT: add temperature_filerecord "
                                    "(the feature temperature is not in gwe.ucn)")
        p = files["TEMPERATURE"]
    h = flopy.utils.HeadFile(str(p), text="TEMPERATURE")
    times = np.array(h.get_times())
    data = h.get_alldata().reshape(len(times), -1)
    if not 1 <= int(feature) <= data.shape[1]:
        raise IndexError(f"feature {feature} out of range 1..{data.shape[1]} (1-based)")
    vals = data[:, int(feature) - 1]
    if isinstance(time, str) and time == "all":
        return times, vals
    return float(vals[_nearest(times, time)])


def feature_energy(ws_or_file, term, feature=None, time=None, package=None, model=None):
    """Energy rate (E/T, J/d with DAYS) of one term of the SFE/LKE/MWE/UZE budget file (BUDGET FILEOUT),
    summed over all features or for `feature` (1-based); + = INTO the feature (MF6 sign in that file).
    Terms: GWF, STORAGE, FLOW-JA-FACE, EXT-INFLOW, RAINFALL, EVAPORATION, RUNOFF, WITHDRAWAL, EXT-OUTFLOW,
    STRMBD-COND / LAKEBED-COND / WELLBORE-COND, RATE, INFILTRATION, FROM-MVR, TO-MVR."""
    p = Path(ws_or_file)
    if p.is_dir():
        ft, pn, fpn, files = _gwe_feature_pkg(p, package, model)
        if "BUDGET" not in files:
            raise FileNotFoundError(f"{pn} has no BUDGET FILEOUT: add budget_filerecord")
        p = files["BUDGET"]
    cb = flopy.utils.CellBudgetFile(str(p))
    names = [n.decode().strip() for n in cb.get_unique_record_names()]
    if term.upper() not in names:
        raise KeyError(f"term {term!r} not in {p.name}: {names}")
    recs = cb.get_data(text=term.upper())
    times = np.array(cb.get_times())
    vals = np.array([float(d["q"][d["node"] == int(feature)].sum()) if feature is not None else float(d["q"].sum())
                     for d in recs])
    if isinstance(time, str) and time == "all":
        return times, vals
    return float(vals[_nearest(times, time)])


# ============================================================================ HFB (from hfb-builder/tools_hfb.py)
# HFB writes NO budget term: its effect is inside FLOW-JA-FACE. hfb_flows pairs the HFB input with
# heads and FLOW-JA-FACE: per barrier the flow through it, the head drop and the hydraulic
# characteristic MF6 actually applied (back-calculated from the flow). cellids 0-based (DIS (k, i, j),
# DISV (k, icell2d)); node = 0-based position in the flattened grid (node + 1 = MF6 node). DIS + DISV.
def hfb_model_files(ws, model=None):
    """(model name, {FTYPE: [(fname, pname)]}, name-file OPTIONS lines) of the GWF model `model` (or the only one)."""
    ws = Path(ws)
    gwfs = []
    for l in _block(_read_lines(ws / "mfsim.nam"), "MODELS"):
        t = l.split()
        if len(t) >= 3 and t[0].upper() == "GWF6":
            gwfs.append((t[2].strip("'\""), t[1].strip("'\"")))
    if model is not None:
        gwfs = [g for g in gwfs if g[0].upper() == model.upper()]
    if len(gwfs) != 1:
        raise ValueError(f"{len(gwfs)} GWF models match in {ws}: pass model=<name>")
    name, nam = gwfs[0]
    pk, count = {}, {}
    nl = _read_lines(ws / nam)
    for l in _block(nl, "PACKAGES"):
        s = l.split()
        if len(s) >= 2:
            ft = s[0].upper()
            count[ft] = count.get(ft, 0) + 1
            pk.setdefault(ft, []).append((s[1].strip("'\""), s[2].strip("'\"") if len(s) > 2 else f"{ft[:-1]}-{count[ft]}"))
    return name, pk, _block(nl, "OPTIONS")


def _hfb_oc_out(ws, pk, key):
    for fn, _ in pk.get("OC6", []):
        for l in _read_lines(Path(ws) / fn):
            t = l.split()
            if len(t) >= 3 and t[0].upper() == key and t[1].upper() == "FILEOUT":
                return Path(ws) / t[2].strip("'\"")
    return None


# ---------------------------------------------------------------------------- HFB: grid geometry
class HfbGrid:
    """Geometry from the binary grid file (DIS or DISV): nodes, connections, face widths, cl1/cl2."""

    def __init__(self, grb):
        g = flopy.mf6.utils.MfGrdFile(str(grb), verbose=False)
        self.g = g
        self.type = g.grid_type.upper()                      # DIS / DISV / DISU
        self.ia, self.ja = np.asarray(g.ia), np.asarray(g.ja)
        self.nodes = int(g.nodes)
        self.nlay = int(g.nlay) if g.nlay is not None else 1
        self.idomain = np.asarray(g.idomain).ravel() if g.idomain is not None else np.ones(self.nodes, int)
        botm = np.asarray(g.bot).ravel()
        top = np.asarray(g.top).ravel()
        self.bot = botm
        self.top = np.r_[top, botm[:-top.size]] if top.size < self.nodes else top.copy()
        if self.type == "DIS":
            self.nrow, self.ncol = int(g.nrow), int(g.ncol)
            self.ncpl = self.nrow * self.ncol
            self.delr, self.delc = np.asarray(g.delr), np.asarray(g.delc)
        elif self.type == "DISV":
            self.ncpl = int(g.ncpl)
            verts = np.asarray(g.verts)[:, -2:] if np.asarray(g.verts).shape[1] > 2 else np.asarray(g.verts)
            self.verts = verts
            self.iverts = [list(v) for v in g.iverts]
            self.xc = np.asarray(g._datadict["CELLX"])
            self.yc = np.asarray(g._datadict["CELLY"])
        else:
            raise NotImplementedError("DISU grids are not supported by tools_hfb (no face geometry in the .grb)")

    # -- numbering
    def node(self, cellid):
        c = tuple(int(v) for v in cellid)
        if self.type == "DIS":
            k, i, j = c
            if not (0 <= k < self.nlay and 0 <= i < self.nrow and 0 <= j < self.ncol):
                return None
            return k * self.ncpl + i * self.ncol + j
        k, ic = c
        if not (0 <= k < self.nlay and 0 <= ic < self.ncpl):
            return None
        return k * self.ncpl + ic

    def cellid(self, node):
        k, r = divmod(int(node), self.ncpl)
        if self.type == "DIS":
            return (k, r // self.ncol, r % self.ncol)
        return (k, r)

    def connected(self, n, m):
        return m in set(self.ja[self.ia[n] + 1:self.ia[n + 1]])

    def pos(self, n, m):
        """Index in JA (and FLOW-JA-FACE) of connection n -> m, or None."""
        for p in range(self.ia[n] + 1, self.ia[n + 1]):
            if self.ja[p] == m:
                return p
        return None

    def centre(self, n):
        r = int(n) % self.ncpl
        if self.type == "DIS":
            i, j = divmod(r, self.ncol)
            x = self.delr[:j].sum() + 0.5 * self.delr[j]
            y = self.delc.sum() - self.delc[:i].sum() - 0.5 * self.delc[i]
            return x, y
        return float(self.xc[r]), float(self.yc[r])

    def plan_area(self, n):
        r = int(n) % self.ncpl
        if self.type == "DIS":
            i, j = divmod(r, self.ncol)
            return float(self.delr[j] * self.delc[i])
        p = self.verts[self.iverts[r]]
        return float(0.5 * abs(np.dot(p[:, 0], np.roll(p[:, 1], 1)) - np.dot(p[:, 1], np.roll(p[:, 0], 1))))

    def face(self, n, m):
        """(vertical, width, cl1, cl2, direction) of connection n-m. width = face length (horizontal) or
        plan area (vertical); cl = distance from each centre to the face; direction 'x', 'y', 'z' or 'xy'."""
        if n // self.ncpl != m // self.ncpl:
            thk_n, thk_m = self.top[n] - self.bot[n], self.top[m] - self.bot[m]
            return True, self.plan_area(n), 0.5 * thk_n, 0.5 * thk_m, "z"
        rn, rm = n % self.ncpl, m % self.ncpl
        if self.type == "DIS":
            i1, j1 = divmod(rn, self.ncol)
            i2, j2 = divmod(rm, self.ncol)
            if i1 == i2:
                return False, float(self.delc[i1]), 0.5 * self.delr[j1], 0.5 * self.delr[j2], "x"
            return False, float(self.delr[j1]), 0.5 * self.delc[i1], 0.5 * self.delc[i2], "y"
        shared = [v for v in self.iverts[rn] if v in set(self.iverts[rm])]
        pts = np.unique(np.round(self.verts[shared], 9), axis=0)
        if len(pts) < 2:
            return False, 0.0, np.nan, np.nan, "xy"
        a, b = pts[0], pts[-1]
        w = float(np.hypot(*(b - a)))
        cl = []
        for r in (rn, rm):                                    # perpendicular distance centre -> edge line
            c = np.array([self.xc[r], self.yc[r]])
            cl.append(abs((b[0] - a[0]) * (a[1] - c[1]) - (a[0] - c[0]) * (b[1] - a[1])) / w)
        return False, w, cl[0], cl[1], "xy"

    def face_segment(self, n, m):
        """Plan-view end points ((x1, y1), (x2, y2)) of the face between horizontal neighbours n and m."""
        rn, rm = n % self.ncpl, m % self.ncpl
        if self.type == "DIS":
            i1, j1 = divmod(rn, self.ncol)
            i2, j2 = divmod(rm, self.ncol)
            xe = np.r_[0.0, np.cumsum(self.delr)]
            ye = self.delc.sum() - np.r_[0.0, np.cumsum(self.delc)]          # row edges, north -> south
            if i1 == i2:
                x = xe[max(j1, j2)]
                return (x, ye[i1 + 1]), (x, ye[i1])
            y = ye[max(i1, i2)]
            return (xe[j1], y), (xe[j1 + 1], y)
        shared = [v for v in self.iverts[rn] if v in set(self.iverts[rm])]
        pts = np.unique(np.round(self.verts[shared], 9), axis=0)
        return tuple(pts[0]), tuple(pts[-1])

    def skew_deg(self, n, m):
        """Angle (degrees) between the centre-to-centre line and the face normal (0 = orthogonal face)."""
        if n // self.ncpl != m // self.ncpl:
            return 0.0
        (x1, y1), (x2, y2) = self.face_segment(n, m)
        (xa, ya), (xb, yb) = self.centre(n), self.centre(m)
        f = np.array([x2 - x1, y2 - y1])
        c = np.array([xb - xa, yb - ya])
        cosang = abs(f @ c) / (np.linalg.norm(f) * np.linalg.norm(c))
        return float(np.degrees(np.arcsin(min(1.0, cosang))))


# ---------------------------------------------------------------------------- HFB: HFB input
def _hfb_files(ws, pk, package=None):
    files = pk.get("HFB6", [])
    if package is not None:
        files = [f for f in files if f[1].upper() == package.upper()]
    return files


def read_hfb(ws, model=None, kper=None, package=None, grid=None):
    """Barriers of stress period `kper` (1-based; None = the last PERIOD block), carried over as in MF6.
    Several HFB packages are concatenated (pass package= for one)."""
    ws = Path(ws)
    name, pk, _ = hfb_model_files(ws, model)
    grid = grid or HfbGrid(_hfb_grb(ws, name, pk))
    nid = 3 if grid.type == "DIS" else 2
    out = []
    for fn, pname in _hfb_files(ws, pk, package):
        lines = _read_lines(ws / fn)
        periods = {}
        cur = None
        for l in lines:
            u = l.upper().split()
            if not u:
                continue
            if u[0] == "BEGIN" and len(u) > 2 and u[1] == "PERIOD":
                cur = int(u[2])
                periods[cur] = []
                continue
            if u[0] == "END" and len(u) > 1 and u[1] == "PERIOD":
                cur = None
                continue
            if cur is not None:
                t = l.split()
                if t[0].upper() == "OPEN/CLOSE":
                    rows = [x.split() for x in _read_lines(ws / t[1].strip("'\"")) if x]
                else:
                    rows = [t]
                periods[cur].extend(rows)
        if not periods:
            continue
        use = max(periods) if kper is None else max([p for p in periods if p <= kper], default=None)
        if use is None:
            continue
        for t in periods[use]:
            c1 = tuple(int(v) - 1 for v in t[:nid])
            c2 = tuple(int(v) - 1 for v in t[nid:2 * nid])
            out.append(dict(cellid1=c1, cellid2=c2, node1=grid.node(c1), node2=grid.node(c2),
                            hydchr=float(t[2 * nid].replace("d", "e").replace("D", "e")), period=use, package=pname))
    return out


def _hfb_grb(ws, name, pk):
    for ft in ("DIS6", "DISV6", "DISU6"):
        if ft in pk:
            fn = pk[ft][0][0]
            p = Path(ws) / (fn + ".grb")
            if p.exists():
                return p
            p = Path(ws) / f"{name}.{ft[:-1].lower()}.grb"
            if p.exists():
                return p
    raise FileNotFoundError(f"no binary grid file (.grb) for model {name} in {ws}")


# ---------------------------------------------------------------------------- HFB: NPF
def _hfb_npf(ws, name):
    """(k, k22, k33, icelltype, xt3d, alternative cell averaging) of the model, flattened per node."""
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), verbosity_level=0,
                                      load_only=["dis", "disv", "disu", "npf", "tdis", "ims"])
    gwf = sim.get_model(name)
    npf = gwf.get_package("npf")
    nn = gwf.modelgrid.nnodes

    def arr(a, default=None):
        v = a.get_data() if a is not None else None
        if v is None:
            return None if default is None else np.full(nn, default, float)
        return np.broadcast_to(np.asarray(v, float), gwf.modelgrid.shape).ravel().copy() if np.ndim(v) else np.full(nn, float(v))

    k = arr(npf.k)
    k22 = arr(npf.k22)
    k33 = arr(npf.k33)
    ict = arr(npf.icelltype, 0.0).astype(int)
    xt3d = bool(npf.xt3doptions.get_data()) if npf.xt3doptions is not None else False
    alt = npf.alternative_cell_averaging.get_data() if npf.alternative_cell_averaging is not None else None
    return k, (k if k22 is None else k22), (k if k33 is None else k33), ict, xt3d, alt


# ---------------------------------------------------------------------------- HFB: flows through barriers
def _hfb_last(f, text=None, time=None):
    times = f.get_times()
    t = times[-1] if time is None else min(times, key=lambda x: abs(x - time))
    return (f.get_data(totim=t, text=text) if text else f.get_data(totim=t)), t


def hfb_flows(ws, time=None, model=None, package=None):
    """One dict per barrier of the period active at `time` (None = last saved time), DIS and DISV:
    cellid1, cellid2, node1, node2 (0-based), hydchr (input), period, package, q (L3/T, + = cellid1 ->
    cellid2, from FLOW-JA-FACE), h1, h2, dh = h1 - h2, vertical, width (face length; plan area if
    vertical), thk (face height used by HFB), c_aq (cell-to-cell conductance without the barrier),
    c_eff = q / dh, hydchr_eff (back-calculated; for hydchr < 0: the multiplier c_eff / c_aq, reported
    negative), wall_drop = q / (hydchr x area) (head drop inside the wall), adjacent, active, xt3d,
    newton, time. hydchr_eff equals hydchr when MF6 applied the barrier as documented (confined or
    Picard: face height = mean (saturated) thickness of the two cells; NEWTON: upstream). Needs OC
    HEAD and BUDGET saved."""
    ws = Path(ws)
    name, pk, opts = hfb_model_files(ws, model)
    grid = HfbGrid(_hfb_grb(ws, name, pk))
    hds, cbc = _hfb_oc_out(ws, pk, "HEAD"), _hfb_oc_out(ws, pk, "BUDGET")
    if hds is None or cbc is None:
        raise FileNotFoundError("OC must save HEAD and BUDGET (head_filerecord, budget_filerecord, saverecord ALL)")
    hf = flopy.utils.HeadFile(str(hds))
    h, t = _hfb_last(hf, time=time)
    h = np.asarray(h, float).ravel()
    bf = flopy.utils.CellBudgetFile(str(cbc), precision="double")
    fja, _ = _hfb_last(bf, "FLOW-JA-FACE", t)
    fja = np.asarray(fja[0] if isinstance(fja, list) else fja, float).ravel()
    kper = _hfb_period_of(ws, t)
    bars = read_hfb(ws, name, kper, package, grid)
    k, k22, k33, ict, xt3d, alt = _hfb_npf(ws, name)
    newton = any(l.upper().startswith("NEWTON") for l in opts)
    out = []
    for b in bars:
        n, m = b["node1"], b["node2"]
        d = dict(b, q=np.nan, h1=np.nan, h2=np.nan, dh=np.nan, vertical=None, width=np.nan, thk=np.nan,
                 c_aq=np.nan, c_eff=np.nan, hydchr_eff=np.nan, wall_drop=np.nan, xt3d=xt3d, newton=newton,
                 adjacent=False, active=False, time=t)
        if n is None or m is None:
            out.append(d)
            continue
        d["active"] = bool(grid.idomain[n] > 0 and grid.idomain[m] > 0)
        d["adjacent"] = grid.connected(n, m)
        d["h1"], d["h2"] = h[n], h[m]
        if not d["adjacent"]:
            out.append(d)
            continue
        p = grid.pos(n, m)
        d["q"] = -fja[p]                       # FLOW-JA-FACE at n for m is flow INTO n
        vert, w, cl1, cl2, dirn = grid.face(n, m)
        d["vertical"], d["width"] = vert, w
        wet = abs(h[n]) < DRY and abs(h[m]) < DRY
        if not wet:
            out.append(d)
            continue
        d["dh"] = h[n] - h[m]

        def sat(c):
            if ict[c] == 0:
                return grid.top[c] - grid.bot[c]
            return float(np.clip(min(h[c], grid.top[c]) - grid.bot[c], 0.0, None))
        if vert:
            upper, lower = (n, m) if n < m else (m, n)
            c_aq = w / (0.5 * (grid.top[upper] - grid.bot[upper]) / k33[upper] +
                        0.5 * (grid.top[lower] - grid.bot[lower]) / k33[lower])
            thk, area = 1.0, w
        else:
            kk = k22 if dirn == "y" else k
            if newton and (ict[n] != 0 or ict[m] != 0):
                up = n if h[n] >= h[m] else m
                s_up = sat(up)
                tn, tm = kk[n] * s_up, kk[m] * s_up
                thk = s_up
            else:
                sn, sm = sat(n), sat(m)
                tn, tm = kk[n] * sn, kk[m] * sm
                thk = 0.5 * (sn + sm)
            c_aq = w * tn * tm / (tn * cl2 + tm * cl1) if tn > 0 and tm > 0 else 0.0
            area = w * thk
        d["thk"], d["c_aq"] = thk, c_aq
        if abs(d["dh"]) > 1e-9 and c_aq > 0:
            ce = d["q"] / d["dh"]
            d["c_eff"] = ce
            if b["hydchr"] > 0:
                inv = 1.0 / ce - 1.0 / c_aq if ce > 0 else np.inf
                d["hydchr_eff"] = (1.0 / inv) / area if inv > 0 else np.inf
                d["wall_drop"] = d["q"] / (b["hydchr"] * area)
            elif b["hydchr"] < 0:
                d["hydchr_eff"] = -ce / c_aq                  # reported as a (negative) multiplier
            else:
                d["hydchr_eff"] = ce / area if area > 0 else np.nan
        out.append(d)
    return out


def _hfb_period_of(ws, t):
    """1-based stress period containing time t (from the TDIS input)."""
    for l in _block(_read_lines(Path(ws) / "mfsim.nam"), "TIMING"):
        s = l.split()
        if len(s) >= 2 and s[0].upper() == "TDIS6":
            per = [float(x.split()[0]) for x in _block(_read_lines(Path(ws) / s[1].strip("'\"")), "PERIODDATA") if x]
            end = np.cumsum(per)
            return int(np.searchsorted(end, t - 1e-9 * max(1.0, abs(t)))) + 1
    return 1


# ============================================================================ IST / SRC (from ist-builder/tools_ist.py)
# Porosity convention (MF6 >= 6.4): bulk mobile porosity = MST porosity x (1 - sum volfrac), bulk
# immobile porosity = IST porosity x volfrac; bulk densities likewise per DOMAIN volume.
# ---------------------------------------------------------------------------- IST: input discovery
def _ist_ws(ws_or_file):
    p = Path(ws_or_file)
    return p if p.is_dir() else p.parent


@lru_cache(maxsize=4)
def _ist_load(ws: str, mtime: float):
    return flopy.mf6.MFSimulation.load(sim_ws=ws, verbosity_level=0, load_only=None)


def _ist_load_sim(ws):
    ws = _ist_ws(ws)
    return _ist_load(str(ws.resolve()), (ws / "mfsim.nam").stat().st_mtime)


def _ist_gwt_model(ws, model=None):
    sim = _ist_load_sim(ws)
    names = [m for m in sim.model_names if sim.get_model(m).model_type.lower().startswith("gwt")]
    if not names:
        raise ValueError(f"no GWT model in {ws}")
    if model is None:
        if len(names) > 1:
            raise ValueError(f"several GWT models {names}: pass model=")
        model = names[0]
    return sim, sim.get_model(model)


def _ist_gwf_of(sim, gwt):
    """Name of the GWF model coupled to gwt by a GWF6-GWT6 exchange (None: FMI)."""
    nam = (Path(sim.simulation_data.mfpath.get_sim_path()) / "mfsim.nam").read_text(errors="replace")
    for m in re.finditer(r"^\s*GWF6-GWT6\s+\S+\s+(\S+)\s+(\S+)", nam, re.M | re.I):
        if m.group(2).lower() == gwt.name.lower():
            return m.group(1)
    return None


def _ist_packages(gwt):
    return [p for p in gwt.packagelist if p.package_type.lower() == "ist"]


def _ist_arr(pkg, name, shape, default=None):
    if pkg is None:
        return None if default is None else np.full(shape, float(default))
    d = getattr(pkg, name, None)
    a = None if d is None else d.array
    if a is None:
        return None if default is None else np.full(shape, float(default))
    return np.broadcast_to(np.asarray(a, float), shape).copy()


def _ist_opt(pkg, name):
    d = getattr(pkg, name, None) if pkg is not None else None
    v = None if d is None else d.get_data()
    return v


def _ist_fileout(pkg, rec):
    """File name of a *_filerecord option (e.g. cim_filerecord) or None."""
    d = getattr(pkg, rec, None)
    v = None if d is None else d.get_data()
    if v is None or len(v) == 0:
        return None
    return str(v[0][0])


def _ist_volumes(gwt):
    mg = gwt.modelgrid
    thick = np.asarray(mg.cell_thickness, float)
    if mg.grid_type == "structured":
        area = np.outer(mg.delc, mg.delr)[None, :, :] * np.ones((mg.nlay, 1, 1))
    elif mg.grid_type == "vertex":
        a = []
        for i in range(mg.ncpl):
            v = np.asarray(mg.get_cell_vertices(i), float)
            x, y = v[:, 0], v[:, 1]
            a.append(0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))
        area = np.broadcast_to(np.asarray(a), (mg.nlay, mg.ncpl))
    else:
        raise ValueError("mass_inventory supports DIS and DISV grids")
    return np.asarray(area, float).reshape(thick.shape) * thick


def _ist_props(ws, model=None):
    """Model properties as arrays (shape of the grid). Bulk values are per CELL volume."""
    sim, gwt = _ist_gwt_model(ws, model)
    vol = _ist_volumes(gwt)
    shp = vol.shape
    mst = gwt.get_package("MST")
    ists = _ist_packages(gwt)
    vf = [_ist_arr(p, "volfrac", shp, 0.0) for p in ists]
    fm = 1.0 - (np.sum(vf, axis=0) if vf else 0.0)
    p = dict(vol=vol, shape=shp, fm=fm, mst_por=_ist_arr(mst, "porosity", shp),
             sorption=(_ist_opt(mst, "sorption") or None), decay1=bool(_ist_opt(mst, "first_order_decay")),
             decay0=bool(_ist_opt(mst, "zero_order_decay")),
             rho=_ist_arr(mst, "bulk_density", shp, 0.0), kd=_ist_arr(mst, "distcoef", shp, 0.0),
             sp2=_ist_arr(mst, "sp2", shp, 0.0), lam=_ist_arr(mst, "decay", shp, 0.0),
             lams=_ist_arr(mst, "decay_sorbed", shp, 0.0),
             strt=_ist_arr(gwt.get_package("IC"), "strt", shp, 0.0), ist=[])
    p["theta_m"] = p["mst_por"] * fm
    for pk, f in zip(ists, vf):
        cim0 = _ist_arr(pk, "cim", shp)
        p["ist"].append(dict(
            pname=pk.package_name, volfrac=f, por=_ist_arr(pk, "porosity", shp), theta=_ist_arr(pk, "porosity", shp) * f,
            zetaim=_ist_arr(pk, "zetaim", shp), cim0=np.zeros(shp) if cim0 is None else cim0, cim_given=cim0 is not None,
            sorption=(_ist_opt(pk, "sorption") or None), decay1=bool(_ist_opt(pk, "first_order_decay")),
            decay0=bool(_ist_opt(pk, "zero_order_decay")),
            rho=_ist_arr(pk, "bulk_density", shp, 0.0), kd=_ist_arr(pk, "distcoef", shp, 0.0), sp2=_ist_arr(pk, "sp2", shp, 0.0),
            lam=_ist_arr(pk, "decay", shp, 0.0), lams=_ist_arr(pk, "decay_sorbed", shp, 0.0),
            cim_file=_ist_fileout(pk, "cim_filerecord"), csv_file=_ist_fileout(pk, "budgetcsv_filerecord")))
    dsp = gwt.get_package("DSP")
    p["alh"] = _ist_arr(dsp, "alh", shp, 0.0)
    p["ath1"] = _ist_arr(dsp, "ath1", shp, 0.0)
    p["diffc"] = _ist_arr(dsp, "diffc", shp, 0.0)
    p["gwt"], p["sim"] = gwt.name, sim
    p["gwf"] = _ist_gwf_of(sim, gwt)
    return p


def _sorbed(c, sorption, kd, sp2):
    """Sorbed concentration (mass per mass of solid) for the MF6 isotherms."""
    c = np.maximum(c, 0.0)
    s = (sorption or "").lower()
    if not s:
        return np.zeros_like(c)
    if s == "linear":
        return kd * c
    if s == "freundlich":
        return kd * c ** sp2
    if s == "langmuir":
        return kd * sp2 * c / (1.0 + kd * c)
    raise ValueError(f"unknown sorption {sorption}")


# ---------------------------------------------------------------------------- IST: readers
def _ist_pick(p, package):
    if not p["ist"]:
        raise ValueError("no IST package in this GWT model")
    if package is None:
        return p["ist"][0]
    for d in p["ist"]:
        if d["pname"].lower() == str(package).lower():
            return d
    raise ValueError(f"IST package {package!r} not found: {[d['pname'] for d in p['ist']]}")


def _ist_cim_path(ws_or_file, model=None, package=None):
    f = Path(ws_or_file)
    if f.is_file():
        return f
    d = _ist_pick(_ist_props(f, model), package)
    if not d["cim_file"]:
        raise FileNotFoundError(
            f"IST {d['pname']} writes no immobile concentration: add cim_filerecord='<model>.cim' to "
            "ModflowGwtist (the .ucn holds the MOBILE concentration only; OC CONCENTRATION sets how often)")
    return f / d["cim_file"]


def immobile_concentration(ws_or_file, time=None, model=None, package=None):
    """Immobile-domain concentration array at `time` (None = last saved, number = nearest saved time),
    or (times, arrays) for time="all". Dry/inactive cells are nan."""
    hf = flopy.utils.HeadFile(str(_ist_cim_path(ws_or_file, model, package)), text="CIM")
    times = np.array(hf.get_times())
    allc = hf.get_alldata()
    allc = np.where(np.abs(allc) >= DRY, np.nan, allc)
    if isinstance(time, str) and time == "all":
        return times, allc
    i = len(times) - 1 if time is None else int(np.argmin(np.abs(times - float(time))))
    return allc[i]


def _ist_saturation(ws, p, time):
    if not p["gwf"]:
        return np.ones(p["shape"])
    cbcs = list(_ist_ws(ws).glob(f"{p['gwf']}.cbc")) + list(_ist_ws(ws).glob(f"{p['gwf']}.bud"))
    for cbcp in cbcs:
        cbc = _cbc(cbcp)
        rec = _cbc_records(cbc, "DATA-SAT")
        if rec:
            ts = np.array([r[0] for r in rec])
            i = len(ts) - 1 if time is None else int(np.argmin(np.abs(ts - float(time))))
            d = rec[i][2]
            s = np.ones(int(np.prod(p["shape"])))
            s[np.asarray(d["node"]) - 1] = np.asarray(d["sat"], float)
            return s.reshape(p["shape"])
    return np.ones(p["shape"])


def _cnc_mask(ws, model=None):
    """Boolean grid array: cells listed in any period of any CNC package (their mass is not in the budget)."""
    sim, gwt = _ist_gwt_model(ws, model)
    shp = _ist_volumes(gwt).shape
    m = np.zeros(int(np.prod(shp)), bool)
    for pk in gwt.packagelist:
        if pk.package_type.lower() != "cnc":
            continue
        for rec in (pk.stress_period_data.get_data() or {}).values():
            for cid in rec["cellid"]:
                m[np.ravel_multi_index(tuple(int(c) for c in cid), shp)] = True
    return m.reshape(shp)


def mass_inventory(ws, time=None, model=None, initial=False, exclude_cnc=False):
    """Solute mass (M) in every storage compartment at `time` (None = last saved), or at t = 0 with
    initial=True (from IC strt and IST cim). exclude_cnc=True leaves out CNC cells. Aqueous terms use the GWF saturation (DATA-SAT, 1 if not
    saved); sorbed terms are per solid mass (verified for saturated cells)."""
    ws = _ist_ws(ws)
    p = _ist_props(ws, model)
    shp = p["shape"]
    if initial:
        cm = p["strt"]
        sat = _ist_saturation(ws, p, 0.0)
    else:
        ucn = ws / f"{p['gwt']}.ucn"
        oc = _oc_file(ws, p["gwt"], "CONCENTRATION")
        if oc:
            ucn = Path(oc)
        hf = flopy.utils.HeadFile(str(ucn), text="CONCENTRATION")
        times = np.array(hf.get_times())
        i = len(times) - 1 if time is None else int(np.argmin(np.abs(times - float(time))))
        time = float(times[i])
        cm = hf.get_alldata()[i].reshape(shp)
        sat = _ist_saturation(ws, p, time)
    wet = (np.abs(cm) < DRY) & (sat > 0)
    if exclude_cnc:     # a CNC cell's content jumps to the fixed C outside the budget
        wet &= ~_cnc_mask(ws, model)
    cm = np.where(wet, cm, 0.0)
    V = p["vol"]
    out = dict(time=0.0 if initial else time)
    out["mobile_aqueous"] = float(np.sum(p["theta_m"] * sat * cm * V))
    out["mobile_sorbed"] = float(np.sum(p["rho"] * p["fm"] * _sorbed(cm, p["sorption"], p["kd"], p["sp2"]) * V * wet))
    ia = isb = 0.0
    for d in p["ist"]:
        if initial:
            ci = d["cim0"]
        else:
            if not d["cim_file"]:
                raise FileNotFoundError(f"IST {d['pname']}: no cim_filerecord, immobile mass unknown")
            ci = immobile_concentration(ws / d["cim_file"], time=time).reshape(shp)
        ci = np.where(wet & np.isfinite(ci), ci, 0.0)
        ia += float(np.sum(d["theta"] * sat * ci * V))
        isb += float(np.sum(d["rho"] * d["volfrac"] * _sorbed(ci, d["sorption"], d["kd"], d["sp2"]) * V * wet))
    out["immobile_aqueous"], out["immobile_sorbed"] = ia, isb
    out["total"] = out["mobile_aqueous"] + out["mobile_sorbed"] + ia + isb
    out["immobile_share"] = (ia + isb) / out["total"] if out["total"] > 0 else float("nan")
    return out


# ---------------------------------------------------------------------------- IST: .lst budget tables
# MF6 prints the numbers with fixed widths (I5, I4): from stress period 1000 on the header reads
# "STRESS PERIOD1000" with no space, so the number may follow the words directly.
_MASS_TAB = re.compile(r"^\s*MASS BUDGET FOR (.+?) AT END OF TIME STEP\s*(\d+),\s*STRESS PERIOD\s*(\d+)", re.M)


def _lst_mass_tables(lst):
    """{table name upper: [(kstp, kper, [(term, pkg, 'IN'|'OUT', cumulative, rate)])]} of a GWT .lst."""
    lines = Path(lst).read_text(errors="replace").splitlines()
    out = {}
    i, n = 0, len(lines)
    while i < n:
        m = _MASS_TAB.match(lines[i])
        if not m:
            i += 1
            continue
        name, kstp, kper = m.group(1).strip().upper(), int(m.group(2)), int(m.group(3))
        rows, part = [], None
        i += 1
        while i < n and "PERCENT DISCREPANCY" not in lines[i]:
            s = lines[i].strip()
            if s.startswith("IN:"):
                part = "IN"
            elif s.startswith("OUT:"):
                part = "OUT"
            else:
                r = _ROW.match(lines[i])
                if r and part and not r.group(1).upper().startswith(("TOTAL", "IN - OUT")):
                    rows.append((r.group(1).strip().upper(), r.group(5).strip().upper(), part,
                                 _num(r.group(2)), _num(r.group(4))))
            i += 1
        out.setdefault(name, []).append((kstp, kper, rows))
    return out


def ist_budget(ws, term, package=None, model=None, part="net", cumulative=True):
    """IST package budget term at the last printed step (cumulative mass or rate); + = IN column
    (for STORAGE-*: IN = mass released from immobile storage; DECAY-*: OUT = mass decayed)."""
    ws = _ist_ws(ws)
    p = _ist_props(ws, model)
    d = _ist_pick(p, package)
    tabs = _lst_mass_tables(ws / f"{p['gwt']}.lst")
    t = tabs.get(d["pname"].upper())
    if not t:
        raise KeyError(f"no IST budget table for {d['pname']} in the .lst: set OC printrecord BUDGET")
    rows = [r for r in t[-1][2] if r[0] == str(term).upper()]
    if not rows:
        raise KeyError(f"term {term!r} not in the {d['pname']} table: {sorted({r[0] for r in t[-1][2]})}")
    k = 3 if cumulative else 4
    vin = sum(r[k] for r in rows if r[2] == "IN")
    vout = sum(r[k] for r in rows if r[2] == "OUT")
    return {"net": vin - vout, "in": vin, "out": vout}[part]


def _period_rows(path) -> dict:
    """{0-based period: number of data rows} of every PERIOD block written in an MF6 list-input file. An EMPTY
    block switches every entry off (MF6), but flopy 3.11 drops it on load and repeats the earlier list."""
    out, cur = {}, None
    try:
        lines = Path(path).read_text(errors="replace").splitlines()
    except OSError:
        return out
    for line in lines:
        t = re.split(r"[#!]", line, 1)[0].split()
        if not t:
            continue
        if t[0].upper() == "BEGIN" and len(t) > 2 and t[1].upper() == "PERIOD":
            cur = int(t[2]) - 1
            out[cur] = 0
        elif t[0].upper() == "END" and len(t) > 1 and t[1].upper() == "PERIOD":
            cur = None
        elif cur is not None:
            out[cur] += 1
    return out


def src_expected_mass(ws, package=None, model=None):
    """{pname: sum over stress periods of sum(smassrate x auxmultname value) x perlen} from the SRC input.
    List input persists into later periods until redefined, and an empty PERIOD block switches the source off
    (MF6 rules; flopy drops empty blocks, so they are read from the file). Time-series names raise ValueError."""
    sim, gwt = _ist_gwt_model(ws, model)
    perlen = [float(r[0]) for r in sim.tdis.perioddata.get_data()]
    wsp = Path(sim.simulation_data.mfpath.get_sim_path())
    out = {}
    for pk in gwt.packagelist:
        if pk.package_type.lower() != "src":
            continue
        if package is not None and pk.package_name.lower() != str(package).lower():
            continue
        mult = _ist_opt(pk, "auxmultname")
        spd = pk.stress_period_data.get_data() or {}
        blocks = _period_rows(wsp / pk.filename) if getattr(pk, "filename", None) else {}
        cur, tot = None, 0.0
        for kper, L in enumerate(perlen):
            if kper in spd and spd[kper] is not None and len(spd[kper]):
                cur = spd[kper]
            elif blocks.get(kper) == 0 or kper in spd:
                cur = None
            if cur is None or len(cur) == 0:
                continue
            rate = np.asarray(cur["smassrate"])
            if rate.dtype.kind not in "fi":
                raise ValueError(f"{pk.package_name}: time-series rates; expected mass not computed")
            m = np.asarray(cur[mult], float) if mult else 1.0
            tot += float(np.sum(rate * m)) * L
        out[pk.package_name.upper()] = tot
    return out


# ============================================================================ CSUB (from csub-builder/tools_csub.py)
# Compaction files: CSUB options compaction_filerecord, compaction_interbed/coarse/inelastic/elastic_filerecord,
# zdisplacement_filerecord. Signs: compaction + = the cell got thinner; land subsidence + = surface went
# down; csub_storage + = water released from storage to the aquifer (the GWF budget IN column).
_CSUB_KIND = {"total": ("COMPACTION", "CSUB-COMPACTION"), "interbed": ("COMPACTION_INTERBED", "CSUB-INTERBED"),
         "coarse": ("COMPACTION_COARSE", "CSUB-COARSE"), "inelastic": ("COMPACTION_INELASTIC", "CSUB-INELASTIC"),
         "elastic": ("COMPACTION_ELASTIC", "CSUB-ELASTIC"), "zdisplacement": ("ZDISPLACEMENT", "CSUB-ZDISPLACE")}
_CSUB_ADV = ("Add the CSUB option {opt}_filerecord='<model>.csub.<ext>' (compaction_filerecord, "
        "compaction_interbed_filerecord, compaction_coarse_filerecord, zdisplacement_filerecord, ...).")


def _csub_file(ws_or_file, kind, package=None):
    if kind not in _CSUB_KIND:
        raise ValueError(f"kind must be one of {list(_CSUB_KIND)}")
    key, text = _CSUB_KIND[kind]
    opt = key.lower() if key != "COMPACTION" else "compaction"
    p = _find(ws_or_file, "CSUB6", key, _CSUB_ADV.format(opt=opt), package=package)
    return p, text


def _csub_hf(path, text):
    return flopy.utils.HeadFile(str(path), text=text, precision="double")


def csub_compaction(ws_or_file, kind="total", time=None, cell=None, package=None):
    """Cumulative compaction (m) per cell: array (nlay, nrow, ncol) or one value with cell=(k, i, j) 0-based.
    kind: total | interbed | coarse | inelastic | elastic | zdisplacement. If ws_or_file is the binary file
    itself, `kind` only selects the record text. time=None last, number nearest, "all" -> (times, values)."""
    p = Path(ws_or_file)
    if p.is_file():
        text = _CSUB_KIND[kind][1]
    else:
        p, text = _csub_file(ws_or_file, kind, package)
    f = _csub_hf(p, text)
    times = np.array(f.get_times())
    data = f.get_alldata()
    if cell is not None:
        data = data[(slice(None),) + tuple(int(v) for v in cell)]
    return _pick(times, data, time)


def land_subsidence(ws_or_file, x=None, y=None, time=None, grb=None, package=None):
    """Land subsidence (m, + = down) = z-displacement at the top of layer 1 (the sum of the compaction of
    every cell below). With x, y: bilinear between cell centres (y from the south edge; DIS/DISV via
    mf6_read); without: the maximum over the grid. Falls back to the column sum of total compaction when
    no zdisplacement file is saved. time=None last, number nearest, "all" -> (times, values)."""
    p = Path(ws_or_file)
    try:
        if p.is_file():
            f, text = p, "CSUB-ZDISPLACE"
        else:
            f, text = _csub_file(ws_or_file, "zdisplacement", package)
        hf = _csub_hf(f, text)
        times = np.array(hf.get_times())
        top = hf.get_alldata()[:, 0]
    except FileNotFoundError:
        f, text = _csub_file(ws_or_file, "total", package)
        hf = _csub_hf(f, text)
        times = np.array(hf.get_times())
        top = hf.get_alldata().sum(axis=1)
    if (x is None) != (y is None):
        raise ValueError("give both x and y, or neither (maximum over the grid)")
    if x is None:
        vals = np.array([float(np.max(np.abs(a))) * np.sign(a.ravel()[np.argmax(np.abs(a))]) for a in top])
        return _pick(times, vals, time)
    if grb is None:
        if p.is_file():
            raise ValueError("pass grb=<model>.dis.grb when giving the output file itself")
        grb = _grb_of(p)
    mg = _grid(grb)
    vals = np.array([_at_xy(a[None], mg, 0, x, y) for a in top])
    return _pick(times, vals, time)


def interbed_compaction(ws_or_csv, icsub, time=None, obstype="interbed-compaction"):
    """Compaction of interbed system `icsub` (1-based; flopy packagedata icsubno + 1) from the CSUB OBS csv.
    obstype: interbed-compaction | inelastic-compaction | elastic-compaction | delay-compaction ..."""
    p = Path(ws_or_csv)
    if _is_csv(p):
        csvs = [p]
    else:
        pk = _packages(p, "CSUB6")
        if not pk:
            raise FileNotFoundError(f"no CSUB package in {p}")
        obsf = pk[0][3].get("OBS6")
        if obsf is None:
            raise FileNotFoundError("CSUB has no OBS file: add observations={'<m>.csub.obs.csv': "
                                    "[('ib1', 'interbed-compaction', (icsubno,))]} (flopy id is 0-based)")
        csvs = [Path(pk[0][3].get("OBS6")).parent / _unq(t.split()[3])
                for t in _read_lines(obsf) if t.upper().startswith("BEGIN CONTINUOUS") and len(t.split()) >= 4]
    for csv in csvs:
        types = _obs_types(csv) or {}
        for col, (ot, *ids) in types.items():
            if ot == obstype.lower() and len(ids) == 1 and ids[0].isdigit() and int(ids[0]) == int(icsub):
                t, v = read_obs(csv, col)
                return _pick(t, v, time)
    raise KeyError(f"no {obstype} observation for interbed {icsub} (1-based) in {[str(c) for c in csvs]}: "
                   f"add ('ib{icsub}', '{obstype}', ({int(icsub) - 1},)) to the CSUB observations (flopy is 0-based)")


def csub_storage(ws_or_cbc, time=None, t0=None, t1=None, package=None):
    """CSUB storage terms from the GWF budget: rates (m3/d) at `time`, or volumes (m3) over [t0, t1].
    + = water released to the aquifer (compaction). skeletal = cg_elastic + ib_elastic + ib_inelastic,
    whose volume equals sum(cell area x compaction); water_compressibility is not compaction."""
    p = Path(ws_or_cbc)
    if not p.is_file():
        mname = next((mn for mt, mn, pk in _models(p) if mt == "GWF6" and any(f == "CSUB6" for f, _, _ in pk)),
                     None)
        if mname is None:
            raise FileNotFoundError(f"no GWF model with CSUB in {p}")
        p = _oc_file(p, mname, "BUDGET")
        if p is None:
            raise FileNotFoundError("no GWF budget file: add OC budget_filerecord and CSUB save_flows")
    names = {"cg_elastic": "CSUB-CGELASTIC", "ib_elastic": "CSUB-ELASTIC", "ib_inelastic": "CSUB-INELASTIC",
             "water_compressibility": "CSUB-WATERCOMP"}
    out = {}
    for k, term in names.items():
        try:
            if t1 is not None:
                out[k] = budget_term(p, term, t0=t0 or 0.0, t1=t1, package=package)
            else:
                out[k] = budget_term(p, term, t0=time, package=package)
        except KeyError:
            out[k] = 0.0
    out["skeletal"] = out["cg_elastic"] + out["ib_elastic"] + out["ib_inelastic"]
    return out


def terzaghi_u(tv, nterm=400):
    """Average degree of consolidation U(Tv), doubly drained layer, instantaneous load (Tv = cv t / H^2,
    H = half the bed thickness). U(0.197) = 0.5, U(0.848) = 0.9."""
    tv = np.atleast_1d(np.asarray(tv, float))
    u = np.ones_like(tv)
    for m in range(nterm):
        mm = np.pi * (2 * m + 1) / 2
        u -= 2.0 / mm**2 * np.exp(-mm * mm * np.maximum(tv, 0.0))
    u = np.where(tv <= 0, 0.0, u)
    return float(u[0]) if u.size == 1 else u


def terzaghi_compaction(t, kv, ssv, b, rnb, dh):
    """Delay-interbed compaction (m) t days after a head step dh (m): rnb*b*ssv*dh*U(kv/ssv*t/(b/2)^2).
    b = thickness of ONE bed (MF6 thick_frac), rnb = number of beds, kv in m/d, ssv in 1/m."""
    return rnb * b * ssv * dh * terzaghi_u(kv / ssv * np.asarray(t, float) / (b / 2.0) ** 2)


# ============================================================================ generic threshold
def time_to_threshold(times, values, threshold, direction="up"):
    """First time the series crosses `threshold`, by linear interpolation between saved steps.

    direction="up": from below to >= threshold; "down": from above to <= threshold; "any": either.
    Raises ValueError if it never crosses (or already sits past the threshold at the first time:
    prepend the initial state, e.g. (0, C0), if the series should start before it).
    """
    t = np.asarray(times, float)
    v = np.asarray(values, float)
    if direction not in ("up", "down", "any"):
        raise ValueError("direction must be 'up', 'down' or 'any'")
    if t.shape != v.shape or t.ndim != 1:
        raise ValueError("times and values must be 1D arrays of equal length")
    thr = float(threshold)
    for k in range(len(v) - 1):
        a, b = v[k], v[k + 1]
        if np.isnan(a) or np.isnan(b):
            continue
        up = a < thr <= b
        down = a > thr >= b
        if (direction in ("up", "any") and up) or (direction in ("down", "any") and down):
            return float(t[k] + (thr - a) * (t[k + 1] - t[k]) / (b - a))
    fin = v[~np.isnan(v)]
    if len(fin) == 0:
        raise ValueError("series is all nan")
    first = ""
    if (direction == "up" and fin[0] >= thr) or (direction == "down" and fin[0] <= thr):
        first = f"; the first value {fin[0]:.6g} at t = {t[~np.isnan(v)][0]:g} is already past it"
    raise ValueError(f"threshold {thr:g} never crossed {direction}; series range "
                     f"{fin.min():.6g} .. {fin.max():.6g} over t = {t[0]:g} .. {t[-1]:g}{first}")


# ============================================================================ several models joined by exchanges (from exchange-builder/tools_exchange.py)
# Every model has its OWN name, list, output and .grb file. A value at (x, y) must come from the model
# whose ACTIVE cell holds it: value_at on one model's file cannot see the neighbouring model
# (exchange-builder P8). World x, y from the XORIGIN/YORIGIN in each .grb (exchange-builder P9).
EX_OUTKEY = {"HEAD": "HEAD", "CONCENTRATION": "CONCENTRATION", "TEMPERATURE": "TEMPERATURE"}
EX_MTYPE_OF = {"HEAD": "GWF6", "CONCENTRATION": "GWT6", "TEMPERATURE": "GWE6"}


# ------------------------------------------------------------------------------------------ parsing


@dataclass
class SimModel:
    mtype: str
    name: str
    nam: Path
    packages: list                  # [(ftype, path, pname)]
    lst: Path
    grid_ftype: str = "?"
    grb: Path | None = None
    out: dict = field(default_factory=dict)      # HEAD/CONCENTRATION/TEMPERATURE/BUDGET -> Path

    def pkgs(self, ftype):
        return [p for p in self.packages if p[0] == ftype.upper()]


@dataclass
class Exchange:
    etype: str
    file: Path
    m1: str
    m2: str
    index: int                      # 1-based position in the EXCHANGES block (MF6 names it <ETYPE>_<index>)
    options: dict = field(default_factory=dict)
    aux: list = field(default_factory=list)
    rows: list = field(default_factory=list)     # (cellid1, cellid2, ihc, cl1, cl2, hwva, {aux: v}, boundname)
    nexg: int | None = None
    error: str = ""

    @property
    def budget_name(self):
        return f"{self.etype[:3]}-{self.etype[5:8]}_{self.index}"


def _ex_ndim(ftype):
    return {"DIS6": 3, "DISV6": 2, "DISU6": 1}.get(ftype, 3)


def sim_layout(ws):
    """Models, exchanges (with their rows) and solution groups of the simulation in ws."""
    ws = Path(ws)
    nam = _read_lines(ws / "mfsim.nam")
    models = {}
    for l in _block(nam, "MODELS"):
        t = l.split()
        if len(t) < 2:
            continue
        mtype, mfile = t[0].upper(), _unq(t[1])
        mname = _unq(t[2]) if len(t) > 2 else Path(mfile).stem
        ml = _read_lines(ws / mfile)
        lst = ws / f"{mname}.lst"
        for o in _block(ml, "OPTIONS"):
            s = o.split()
            if len(s) > 1 and s[0].upper() == "LIST":
                lst = ws / _unq(s[1])
        pk, count = [], {}
        for r in _block(ml, "PACKAGES"):
            s = r.split()
            if len(s) < 2:
                continue
            ft = s[0].upper()
            count[ft] = count.get(ft, 0) + 1
            pk.append((ft, ws / _unq(s[1]), (_unq(s[2]) if len(s) > 2 else f"{ft[:-1]}-{count[ft]}").upper()))
        m = SimModel(mtype, mname, ws / mfile, pk, lst)
        for ft, f, _ in pk:
            if ft in ("DIS6", "DISV6", "DISU6"):
                m.grid_ftype = ft
                g = Path(str(f) + ".grb")
                m.grb = g if g.exists() else None
            if ft == "OC6":
                for o in _read_lines(f):
                    s = o.split()
                    if len(s) >= 3 and s[1].upper() == "FILEOUT":
                        m.out[s[0].upper()] = ws / _unq(s[2])
        models[mname.upper()] = m
    exchanges = []
    for i, l in enumerate(_block(nam, "EXCHANGES")):
        t = l.split()
        if len(t) < 4:
            continue
        e = Exchange(t[0].upper(), ws / _unq(t[1]), _unq(t[2]).upper(), _unq(t[3]).upper(), i + 1)
        _ex_read_exchange(e, models)
        exchanges.append(e)
    # GWT/GWE models write no .grb in MF6 6.8.1: use the grid file of their GWF model (same grid)
    for e in exchanges:
        if e.etype in ("GWF6-GWT6", "GWF6-GWE6") and e.m2 in models and e.m1 in models:
            t = models[e.m2]
            if t.grb is None:
                t.grb = models[e.m1].grb
    solutions = []
    for l in _block(nam, "SOLUTIONGROUP"):
        t = l.split()
        if len(t) >= 3 and t[0].upper() != "MXITER":
            solutions.append((t[0].upper(), _unq(t[1]), [_unq(x).upper() for x in t[2:]]))
    return {"ws": ws, "models": models, "exchanges": exchanges, "solutions": solutions}


def _ex_read_exchange(e, models):
    lines = _read_lines(e.file)
    if not lines:
        e.error = f"exchange file {e.file.name} not found"
        return
    opts = {}
    for o in _block(lines, "OPTIONS"):
        s = o.split()
        key = s[0].upper()
        if key == "AUXILIARY":
            e.aux = [x.upper() for x in s[1:]]
        elif len(s) >= 3 and s[1].upper() in ("FILEIN", "FILEOUT"):
            opts[key] = e.file.parent / _unq(s[2])
        else:
            opts[key] = " ".join(s[1:]).upper() if len(s) > 1 else True
    e.options = opts
    for d in _block(lines, "DIMENSIONS"):
        s = d.split()
        if s[0].upper() == "NEXG":
            e.nexg = int(s[1])
    m1, m2 = models.get(e.m1), models.get(e.m2)
    if m1 is None or m2 is None:
        e.error = "model name not in mfsim.nam"
        return
    n1, n2 = _ex_ndim(m1.grid_ftype), _ex_ndim(m2.grid_ftype)
    data = _block(lines, "EXCHANGEDATA")
    if data and data[0].upper().startswith("OPEN/CLOSE"):
        data = [_strip(x) for x in _read_lines(e.file.parent / _unq(data[0].split()[1]))]
    for r in data:
        s = r.split()
        if not s:
            continue
        try:
            c1 = tuple(int(v) - 1 for v in s[:n1])
            c2 = tuple(int(v) - 1 for v in s[n1:n1 + n2])
            p = n1 + n2
            ihc, cl1, cl2, hwva = int(s[p]), float(s[p + 1]), float(s[p + 2]), float(s[p + 3])
            av = {a: float(s[p + 4 + j]) for j, a in enumerate(e.aux)}
            bn = s[p + 4 + len(e.aux)] if len(s) > p + 4 + len(e.aux) else ""
        except (ValueError, IndexError):
            e.error = f"cannot parse exchange row {r!r}"
            return
        e.rows.append((c1, c2, ihc, cl1, cl2, hwva, av, bn))


def sim_coupled(layout, gwf_name, mtype):
    """Names of the mtype (GWT6/GWE6) models coupled to GWF model gwf_name by a GWF6-<mtype> exchange."""
    return [e.m2 for e in layout["exchanges"] if e.etype == f"GWF6-{mtype}" and e.m1 == gwf_name.upper()]


# ------------------------------------------------------------------------------------------ geometry
class Geom:
    """Grid of one model from its .grb, in world coordinates: per 2D cell polygon and centre, per node
    top/bot/idomain; node <-> cellid; IA/JA connectivity. DIS and DISV."""

    def __init__(self, grb):
        g = flopy.mf6.utils.MfGrdFile(str(grb), verbose=False)
        self.type = g.grid_type.upper()
        mg = g.modelgrid
        self.mg = mg
        if self.type == "DISU":
            raise NotImplementedError("DISU grids: geometry checks not implemented")
        if self.type == "DIS":
            self.nlay, self.nrow, self.ncol = mg.nlay, mg.nrow, mg.ncol
            self.ncpl = self.nrow * self.ncol
            xv, yv = np.asarray(mg.xvertices), np.asarray(mg.yvertices)
            self.polys = [np.array([[xv[i, j], yv[i, j]], [xv[i, j + 1], yv[i, j + 1]],
                                    [xv[i + 1, j + 1], yv[i + 1, j + 1]], [xv[i + 1, j], yv[i + 1, j]]])
                          for i in range(self.nrow) for j in range(self.ncol)]
        else:
            self.nlay, self.ncpl = mg.nlay, mg.ncpl
            self.polys = [np.asarray(mg.get_cell_vertices(ic), float) for ic in range(self.ncpl)]
        self.xc = np.ravel(mg.xcellcenters).astype(float)
        self.yc = np.ravel(mg.ycellcenters).astype(float)
        tb = np.asarray(mg.top_botm, float).reshape(self.nlay + 1, self.ncpl)
        self.top, self.bot = tb[:-1], tb[1:]                      # (nlay, ncpl)
        idm = mg.idomain
        self.idomain = np.ones((self.nlay, self.ncpl), int) if idm is None else \
            np.asarray(idm).reshape(self.nlay, self.ncpl).astype(int)
        self.ia = np.asarray(g.ia) if g.ia is not None else None
        self.ja = np.asarray(g.ja) if g.ja is not None else None
        self.area = np.array([_ex_area(p) for p in self.polys])

    def node(self, cellid):
        """0-based node of a 0-based cellid (k, i, j) / (k, icpl); None if out of range."""
        try:
            if self.type == "DIS":
                k, i, j = cellid
                ok = 0 <= k < self.nlay and 0 <= i < self.nrow and 0 <= j < self.ncol
                return k * self.ncpl + i * self.ncol + j if ok else None
            k, c = cellid
            return k * self.ncpl + c if 0 <= k < self.nlay and 0 <= c < self.ncpl else None
        except (TypeError, ValueError):
            return None

    def kc(self, node):
        return divmod(int(node), self.ncpl)

    def cell_at(self, x, y):
        """0-based icpl of the 2D cell holding (x, y), or None."""
        if self.type == "DIS":
            xe = np.asarray(self.mg.xvertices)[0]
            ye = np.asarray(self.mg.yvertices)[:, 0]
            if not (min(xe) - 1e-9 <= x <= max(xe) + 1e-9 and min(ye) - 1e-9 <= y <= max(ye) + 1e-9):
                return None
            j = int(np.clip(np.searchsorted(xe, x, side="right") - 1, 0, self.ncol - 1))
            i = int(np.clip(np.searchsorted(-ye, -y, side="right") - 1, 0, self.nrow - 1))
            return i * self.ncol + j
        from matplotlib.path import Path as MPath
        for ic, p in enumerate(self.polys):
            if MPath(p).contains_point((x, y), radius=1e-9) or MPath(p).contains_point((x, y), radius=-1e-9):
                return ic
        return None


def _ex_area(p):
    p = np.asarray(p, float)
    return 0.5 * abs(np.dot(p[:, 0], np.roll(p[:, 1], -1)) - np.dot(np.roll(p[:, 0], -1), p[:, 1]))


@lru_cache(maxsize=32)
def _ex_geom_cached(path, mtime):
    return Geom(path)


def geom(grb):
    p = str(grb)
    return _ex_geom_cached(p, os.path.getmtime(p))


# ------------------------------------------------------------------------------------------ outputs
def _ex_out_file(m, text):
    key = EX_OUTKEY[text.upper()]
    f = m.out.get(key)
    if f is None or not Path(f).exists():
        raise FileNotFoundError(f"model {m.name}: no {key} FILEOUT in its OC (or the file is missing)")
    return f


@lru_cache(maxsize=64)
def _ex_hfile(path, text, mtime):
    return flopy.utils.HeadFile(path, text=text) if text != "HEAD" else flopy.utils.HeadFile(path)


def model_values(m, text="HEAD", time=None):
    """(nlay, ncpl) array of a model's head/concentration/temperature at `time` (nearest saved; None = last)."""
    f = str(_ex_out_file(m, text))
    hf = _ex_hfile(f, text.upper(), os.path.getmtime(f))
    if time is None:
        a = hf.get_data()
    else:
        times = np.array(hf.get_times())
        a = hf.get_data(totim=float(times[np.argmin(np.abs(times - time))]))
    g = geom(m.grb)
    return np.asarray(a, float).reshape(g.nlay, g.ncpl)


def _ex_layer_pick(g, layer, z):
    """(ncpl,) layer index per 2D cell: the layer holding elevation z, else `layer`."""
    if z is None:
        return np.full(g.ncpl, int(layer))
    k = np.full(g.ncpl, -1)
    for kk in range(g.nlay - 1, -1, -1):
        hit = (g.bot[kk] <= z) & (z <= g.top[kk])
        k[hit] = kk
    return k


def _ex_points(layout, text, time, layer, z):
    mtype = EX_MTYPE_OF[text.upper()]
    pts, vals = [], []
    for m in layout["models"].values():
        if m.mtype != mtype or m.grb is None or EX_OUTKEY[text.upper()] not in m.out:
            continue
        g = geom(m.grb)
        a = model_values(m, text, time)
        k = _ex_layer_pick(g, layer, z)
        ic = np.arange(g.ncpl)
        ok = (k >= 0)
        kk = np.where(ok, k, 0)
        v = a[kk, ic]
        act = ok & (g.idomain[kk, ic] > 0) & (np.abs(v) < DRY)
        pts.append(np.c_[g.xc[act], g.yc[act]])
        vals.append(v[act])
    if not pts:
        raise ValueError(f"no model with a {text} output in {layout['ws']}")
    return np.vstack(pts), np.concatenate(vals)


def value_at_sim(ws, x, y, text="HEAD", time=None, layer=0, z=None):
    """Value at world (x, y) from all models of the type that writes `text` (HEAD: GWF, CONCENTRATION:
    GWT, TEMPERATURE: GWE), piecewise-linear on the Delaunay triangulation of the active wet cell
    centres of every model together (exact at centres, continuous across exchange interfaces).
    layer: 0-based, the same index in every model (Lgr with ncppl = 1); z: an elevation instead."""
    lay = sim_layout(ws)
    pts, vals = _ex_points(lay, text, time, layer, z)
    tri = _delaunay(np.ascontiguousarray(pts).tobytes(), pts.shape)
    s = int(tri.find_simplex([[x, y]])[0])
    if s < 0:                                         # outside the hull of centres: nearest centre
        return float(vals[int(np.argmin(np.hypot(pts[:, 0] - x, pts[:, 1] - y)))])
    b = tri.transform[s, :2] @ (np.array([x, y]) - tri.transform[s, 2])
    w = np.r_[b, 1 - b.sum()]
    return float(w @ vals[tri.simplices[s]])


def model_at(ws, x, y, layer=0, mtype="GWF6"):
    """(model name, 0-based cellid) of the ACTIVE cell holding world (x, y) in `layer`; None if none."""
    lay = sim_layout(ws)
    for m in lay["models"].values():
        if m.mtype != mtype.upper() or m.grb is None:
            continue
        g = geom(m.grb)
        ic = g.cell_at(x, y)
        if ic is None or g.idomain[layer, ic] <= 0:
            continue
        cid = (layer, *divmod(ic, g.ncol)) if g.type == "DIS" else (layer, ic)
        return m.name, cid
    return None


def exchange_records(m1, m2_name, time=None):
    """The budget-file records (FLOW-JA-FACE, imeth 6) of model m1 that connect to model m2_name."""
    f = m1.out.get("BUDGET")
    if f is None or not Path(f).exists():
        return None
    cb = flopy.utils.CellBudgetFile(str(f), precision="double")
    ra = cb.recordarray
    idx = [i for i, r in enumerate(ra) if r["text"].strip().upper() == b"FLOW-JA-FACE" and int(r["imeth"]) == 6
           and r["modelnam2"].strip().upper().decode() == m2_name.upper()]
    if not idx:
        return None
    if time is None:
        i = idx[-1]
    else:
        tt = np.array([float(ra[i]["totim"]) for i in idx])
        i = idx[int(np.argmin(np.abs(tt - time)))]
    return float(ra[i]["totim"]), cb.get_record(i)


def exchange_flows(ws, exchange=0, time=None):
    """Per-row flows of exchange `exchange` (index in the EXCHANGES block, 0-based, or its file name) at
    `time` (nearest saved; None = last), from model 1's budget file (needs SAVE_FLOWS on the exchange
    and BUDGET FILEOUT in model 1's OC). q > 0 = from model 1 into model 2 (L3/T, M/T or E/T)."""
    lay = sim_layout(ws)
    ex = lay["exchanges"]
    e = next((x for x in ex if x.file.name == exchange), None) if isinstance(exchange, str) else \
        [x for x in ex if x.etype.split("-")[0] == x.etype.split("-")[1]][exchange]
    if e is None:
        raise KeyError(f"exchange {exchange!r} not in {ws}/mfsim.nam")
    m1 = lay["models"][e.m1]
    rec = exchange_records(m1, e.m2, time)
    if rec is None:
        raise KeyError(f"no exchange flow record in {m1.name}'s budget file: set save_flows=True on the exchange")
    t, d = rec
    q = -np.asarray(d["q"], float)                    # budget of model 1: q < 0 = out of model 1
    return {"time": t, "q": q, "node1": np.asarray(d["node"]), "node2": np.asarray(d["node2"]),
            "total": float(q.sum()), "model1": e.m1, "model2": e.m2}


# ============================================================================ time series input: TS, TAS, ATS, SPC (from timeseries-builder/tools_timeseries.py)
TS_METHODS = ("STEPWISE", "LINEAR", "LINEAREND")
TS_TIME_TOL = 1e-6          # MF6 accepted a series ending 1e-9 d short of the end, refused 1e-5 d short


@dataclass
class TsSeries:
    name: str
    times: np.ndarray
    values: np.ndarray       # (n,) for TS, (n, ncpl) for TAS
    method: str
    sfac: float = 1.0

    @property
    def t_first(self) -> float:
        return float(self.times[0])

    @property
    def t_last(self) -> float:
        return float(self.times[-1])


# ------------------------------------------------------------------------------------------- parsing
def _ts_lines(path):
    out = []
    for ln in Path(path).read_text(errors="replace").splitlines():
        s = re.split(r"[#!]", ln, 1)[0].strip()
        if s:
            out.append(s)
    return out


def _ts_tok(s):
    try:
        return shlex.split(s, posix=False) if ("'" in s or '"' in s) else s.split()
    except ValueError:
        return s.split()


def _ts_blocks(path):
    """[(BLOCKNAME, header tokens after the name, [token rows])] in file order."""
    out, cur = [], None
    for s in _ts_lines(path):
        t = _ts_tok(s)
        if t[0].upper() == "BEGIN" and len(t) > 1:
            cur = (t[1].upper(), t[2:], [])
            continue
        if t[0].upper() == "END":
            if cur is not None:
                out.append(cur)
            cur = None
            continue
        if cur is not None:
            cur[2].append([x.strip("'\"") for x in t])
    return out


def read_ts(path) -> dict:
    """{NAME: Series} from a TS6 file (NAMES/METHODS/SFACS or the single METHOD/SFAC forms)."""
    names, methods, sfacs, rows = [], [], [], []
    for name, _, body in _ts_blocks(path):
        if name == "ATTRIBUTES":
            for r in body:
                k = r[0].upper()
                if k in ("NAME", "NAMES"):
                    names = r[1:]
                elif k in ("METHOD", "METHODS"):
                    methods = [m.upper() for m in r[1:]]
                elif k in ("SFAC", "SFACS"):
                    sfacs = [float(x) for x in r[1:]]
        elif name == "TIMESERIES":
            rows += [[float(x) for x in r] for r in body]
    if not names:
        raise ValueError(f"{path}: no NAMES in the ATTRIBUTES block")
    if len(methods) == 1:
        methods = methods * len(names)
    if len(sfacs) == 1 and len(names) > 1:
        sfacs = sfacs * len(names)
    if not sfacs:
        sfacs = [1.0] * len(names)
    if len(methods) != len(names) or len(sfacs) != len(names):
        raise ValueError(f"{path}: {len(names)} names, {len(methods)} methods, {len(sfacs)} sfacs")
    a = np.asarray(rows, float)
    if a.ndim != 2 or a.shape[1] != len(names) + 1:
        raise ValueError(f"{path}: TIMESERIES rows must have 1 + {len(names)} columns")
    out = {}
    for k, n in enumerate(names):
        if methods[k] not in TS_METHODS:
            raise ValueError(f"{path}: method {methods[k]!r} of {n} is not one of {TS_METHODS}")
        out[n.upper()] = TsSeries(n, a[:, 0], a[:, k + 1], methods[k], sfacs[k])
    return out


def _ts_read_array(body, i, ncpl, base):
    """Parse one array control record at body[i]; returns (array, next index)."""
    r = body[i]
    k = r[0].upper()
    fac = 1.0
    if "FACTOR" in [x.upper() for x in r]:
        fac = float(r[[x.upper() for x in r].index("FACTOR") + 1])
    if k == "CONSTANT":
        return np.full(ncpl, float(r[1])), i + 1
    if k == "INTERNAL":
        vals, j = [], i + 1
        while len(vals) < ncpl and j < len(body):
            vals += [float(x) for x in body[j]]
            j += 1
        return np.asarray(vals[:ncpl]) * fac, j
    if k == "OPEN/CLOSE":
        vals = np.loadtxt(Path(base) / r[1]).ravel()
        return vals[:ncpl] * fac, i + 1
    raise ValueError(f"array control record {r} not supported")


def read_tas(path, ncpl: int) -> TsSeries:
    """Series of a TAS6 file; values has shape (ntimes, ncpl)."""
    name, method, sfac = None, None, 1.0
    times, arrays = [], []
    for bname, hdr, body in _ts_blocks(path):
        if bname == "ATTRIBUTES":
            for r in body:
                k = r[0].upper()
                if k == "NAME":
                    name = r[1]
                elif k == "METHOD":
                    method = r[1].upper()
                elif k == "SFAC":
                    sfac = float(r[1])
        elif bname == "TIME":
            times.append(float(hdr[0]))
            arr, _ = _ts_read_array(body, 0, ncpl, Path(path).parent)
            arrays.append(arr)
    if name is None or method is None:
        raise ValueError(f"{path}: NAME and METHOD are required in ATTRIBUTES")
    order = np.argsort(times)
    return TsSeries(name, np.asarray(times)[order], np.asarray(arrays)[order], method, sfac)


def ts_package_options(path) -> dict:
    o = {"TS6": [], "TAS6": [], "READASARRAYS": False, "AUXILIARY": [], "BOUNDNAMES": False}
    for name, _, body in _ts_blocks(path):
        if name != "OPTIONS":
            continue
        for r in body:
            k = r[0].upper()
            if k in ("TS6", "TAS6") and len(r) >= 3:
                o[k].append(r[2])
            elif k == "READASARRAYS":
                o["READASARRAYS"] = True
            elif k in ("AUXILIARY", "AUX"):
                o["AUXILIARY"] += [x.upper() for x in r[1:]]
            elif k == "BOUNDNAMES":
                o["BOUNDNAMES"] = True
    return o


def ts_period_blocks(path) -> dict:
    """{kper (1-based): [token rows]} as written (not carried forward)."""
    out = {}
    for name, hdr, body in _ts_blocks(path):
        if name == "PERIOD" and hdr:
            out[int(hdr[0])] = body
    return out


def ts_active_rows(path, kper: int, nper: int | None = None):
    """Rows in force in period kper (MF6 carries the last block forward)."""
    b = ts_period_blocks(path)
    ks = [k for k in b if k <= kper]
    return b[max(ks)] if ks else []


def read_ats(path) -> dict:
    out = {}
    for name, _, body in _ts_blocks(path):
        if name == "PERIODDATA":
            for r in body:
                out[int(r[0])] = tuple(float(x) for x in r[1:6])
    return out


def tdis_info(ws) -> dict:
    ws = Path(ws)
    nam = _ts_blocks(ws / "mfsim.nam")
    tdis = None
    for name, _, body in nam:
        if name == "TIMING":
            for r in body:
                if r[0].upper() == "TDIS6":
                    tdis = ws / r[1]
    if tdis is None:
        raise FileNotFoundError(f"no TDIS6 entry in {ws / 'mfsim.nam'}")
    per, ats_file = [], None
    for name, _, body in _ts_blocks(tdis):
        if name == "PERIODDATA":
            per = [(float(r[0]), int(r[1]), float(r[2])) for r in body]
        elif name == "OPTIONS":
            for r in body:
                if r[0].upper() == "ATS6" and len(r) >= 3:
                    ats_file = ws / r[2]
    starts = list(np.cumsum([0.0] + [p[0] for p in per])[:-1])
    return dict(tdis=tdis, perioddata=per, ats_file=ats_file,
                ats=read_ats(ats_file) if ats_file and ats_file.exists() else {},
                starts=starts, tend=float(sum(p[0] for p in per)))


_ATS_SET = re.compile(r"ATS: time step set to\s+(\S+)\s+for step\s+(\d+)\s+and period\s+(\d+)")
_ATS_RETRY = re.compile(r"Failed solution for step\s+(\d+)\s+and period\s+(\d+) will be retried")


def ats_log(mfsim_lst) -> dict:
    """Steps per ATS period, every dt and the retries, from the 'ATS:' lines of mfsim.lst."""
    dts, retries, lines = {}, 0, []
    with open(mfsim_lst, errors="replace") as fh:
        for ln in fh:
            m = _ATS_SET.search(ln)
            if m:
                dt, kstp, kper = float(m.group(1)), int(m.group(2)), int(m.group(3))
                d = dts.setdefault(kper, {})
                d[kstp] = dt                    # a retried step is set again with the smaller dt
                continue
            if _ATS_RETRY.search(ln):
                retries += 1
                if len(lines) < 5:
                    lines.append(ln.strip())
    return dict(steps={k: len(v) for k, v in dts.items()},
                dts={k: [v[s] for s in sorted(v)] for k, v in dts.items()},
                retries=retries, retry_lines=lines)


# ------------------------------------------------------------------------------------------- semantics
def _ts_antideriv(s: TsSeries, t: float, linear: bool):
    """Integral of the series from t_first to t (vectorised over the value axis)."""
    T, V = s.times, s.values
    if t <= T[0]:
        return np.zeros_like(V[0], dtype=float)
    acc = np.zeros_like(V[0], dtype=float)
    for i in range(len(T) - 1):
        a, b = T[i], T[i + 1]
        if t <= a:
            break
        e = min(t, b)
        if linear:
            if b > a:
                ve = V[i] + (V[i + 1] - V[i]) * (e - a) / (b - a)
            else:
                ve = V[i]
            acc = acc + 0.5 * (V[i] + ve) * (e - a)
        else:
            acc = acc + V[i] * (e - a)
    return acc


def _ts_covered(s: TsSeries, t0: float, t1: float):
    tol = TS_TIME_TOL * max(1.0, abs(t1))
    if t0 < s.t_first - tol or t1 > s.t_last + tol:
        raise ValueError(f"time series {s.name} covers [{s.t_first:g}, {s.t_last:g}] but the step needs "
                         f"[{t0:g}, {t1:g}]: MF6 stops ('Error ... integration for time series' / 'Error getting "
                         "value'); TS times are SIMULATION times from 0, the series must reach the end")


def ts_value_at(s: TsSeries, t: float):
    """Series value at time t (STEPWISE: the last value with time <= t; else linear), times sfac."""
    T, V = s.times, s.values
    if s.method == "STEPWISE":
        i = int(np.searchsorted(T, t, side="right") - 1)
        return V[max(i, 0)] * s.sfac
    i = int(np.clip(np.searchsorted(T, t) - 1, 0, len(T) - 2))
    a, b = T[i], T[i + 1]
    w = 0.0 if b == a else (t - a) / (b - a)
    return (V[i] + (V[i + 1] - V[i]) * w) * s.sfac


def step_value(s: TsSeries, t0: float, t1: float):
    """The value MF6 applies over the step [t0, t1] (tested: details.md P1)."""
    _ts_covered(s, t0, t1)
    if s.method == "LINEAREND":
        return ts_value_at(s, t1)
    if t1 <= t0:
        return ts_value_at(s, t0)
    lin = s.method == "LINEAR"
    return (_ts_antideriv(s, t1, lin) - _ts_antideriv(s, t0, lin)) / (t1 - t0) * s.sfac


def series_integral(s: TsSeries, t0: float, t1: float):
    """Exact integral of the continuous series over [t0, t1] (LINEAREND: the linear interpolant)."""
    _ts_covered(s, t0, t1)
    lin = s.method != "STEPWISE"
    return (_ts_antideriv(s, t1, lin) - _ts_antideriv(s, t0, lin)) * s.sfac


ts_volume = series_integral


# ------------------------------------------------------------------------------------------- output
def step_bounds(cbc) -> list:
    """[(kper, kstp, t0, t1)] (1-based) for every step saved in a budget file."""
    import flopy
    try:
        f = flopy.utils.CellBudgetFile(str(cbc), precision="double")
    except Exception:          # noqa: BLE001
        f = flopy.utils.CellBudgetFile(str(cbc))
    seen, out = set(), []
    for r in f.recordarray:
        key = (int(r["kper"]), int(r["kstp"]))
        if key in seen:
            continue
        seen.add(key)
        t1 = float(r["totim"])
        out.append((key[0], key[1], t1 - float(r["delt"]), t1))
    return out


def saved_times(path) -> np.ndarray:
    import flopy
    p = str(path)
    txt = "CONCENTRATION" if p.lower().endswith((".ucn", ".conc")) else "HEAD"
    try:
        return np.asarray(flopy.utils.HeadFile(p, text=txt).get_times())
    except Exception:          # noqa: BLE001
        return np.asarray(flopy.utils.HeadFile(p).get_times())


# ============================================================================ reactive transport: MST sorbate, decay (from reactive-builder/tools_reactive.py)
def isotherm(c, sorption, kd, sp2=0.0):
    """MF6 MST isotherms (gwt-mst): sorbed concentration S per mass of solid; C < 0 is treated as 0.
    linear: Kd C; freundlich: Kd C^sp2; langmuir: Kd sp2 C / (1 + Kd C) (sp2 = sorption capacity)."""
    return _sorbed(np.asarray(c, float), sorption, kd, sp2)


def _sorb_path(ws_or_file, model=None):
    f = Path(ws_or_file)
    if f.is_file():
        return f
    _, gwt = _ist_gwt_model(f, model)
    mst = gwt.get_package("MST")
    name = _ist_fileout(mst, "sorbate_filerecord")
    if not name:
        raise FileNotFoundError("MST writes no sorbate file: add sorbate_filerecord='<model>.sorb' to ModflowGwtmst "
                                "(S is written whenever OC saves CONCENTRATION)")
    return f / name


def sorbate(ws_or_file, time=None, model=None):
    """Sorbed concentration S (M/M) array from the MST sorbate file at `time` (None = last saved, number =
    nearest saved time, "all" -> (times, arrays)); dry / inactive cells -> nan."""
    hf = flopy.utils.HeadFile(str(_sorb_path(ws_or_file, model)), text="SORBATE")
    times = np.array(hf.get_times())
    a = hf.get_alldata()
    a = np.where(np.abs(a) >= DRY, np.nan, a)
    if isinstance(time, str) and time == "all":
        return times, a
    i = len(times) - 1 if time is None else int(np.argmin(np.abs(times - float(time))))
    return a[i]


def decay_series(ws, model=None, phase="both"):
    """(times, step lengths, decay rate M/T per step, > 0 = mass destroyed) of a GWT model from its .lst
    (OC printrecord BUDGET ALL). phase: "aqueous", "sorbed" or "both"."""
    ws = _ist_ws(ws)
    p = _ist_props(ws, model)
    lst = ws / f"{p['gwt']}.lst"
    terms = {"aqueous": ["DECAY-AQUEOUS"], "sorbed": ["DECAY-SORBED"], "both": ["DECAY-AQUEOUS", "DECAY-SORBED"]}[phase]
    t = dt = None
    tot = 0.0
    for term in terms:
        try:
            tt, dd, vv = _lst_series(str(lst), term, table="MASS")
        except KeyError:
            continue
        if t is None:
            t, dt, tot = tt, dd, -vv
        else:
            tot = tot - vv
    if t is None:
        raise KeyError(f"no DECAY-* term in {lst} (decay off, or OC printrecord BUDGET missing)")
    return t, dt, np.asarray(tot, float)


# ============================================================================ time-varying properties, array/grid stress packages, OBS (from props-builder/tools_props.py)
# Read from the MF6 INPUT FILES (name file, OPTIONS ... FILEIN, PERIOD blocks with MF6's persistence
# rules); DIS grids. Budget record names: RCHA writes "RCHA", EVTA "EVTA"; CHDG/WELG/... keep "CHD", ...
DNODATA = 3.0e30


# ------------------------------------------------------------------------------------ text input
def _pp_strip(line: str) -> str:
    return re.split(r"[#!]", line, maxsplit=1)[0].rstrip()


def _pp_lines(path: Path) -> list[str]:
    try:
        return [_pp_strip(l) for l in Path(path).read_text(errors="replace").splitlines()]
    except OSError:
        return []


def pp_blocks(path) -> list[tuple[str, list[str], list[str]]]:
    """[(NAME, header tokens after the name, [lines])] of every BEGIN ... END block (comments removed)."""
    out, cur = [], None
    for l in _pp_lines(path):
        t = l.split()
        if not t:
            if cur is not None:
                cur[2].append(l)
            continue
        u = t[0].upper()
        if u == "BEGIN" and len(t) > 1:
            cur = (t[1].upper(), t[2:], [])
            continue
        if u == "END" and cur is not None:
            out.append(cur)
            cur = None
            continue
        if cur is not None:
            cur[2].append(l)
    return out


def pp_options(path) -> dict:
    """OPTIONS block as {KEYWORD: [tokens after it]} (last one wins)."""
    o = {}
    for name, _, lines in pp_blocks(path):
        if name == "OPTIONS":
            for l in lines:
                t = l.split()
                if t:
                    o[t[0].upper()] = t[1:]
    return o


def pp_filein(path, ftype: str):
    """File name of an 'FTYPE6 FILEIN fname' option (TVK6, TVS6, OBS6, TS6, TAS6) or None."""
    for l in _pp_lines(path):
        t = l.split()
        if len(t) >= 3 and t[0].upper() == ftype.upper() and t[1].upper() == "FILEIN":
            return Path(path).parent / t[2].strip("'\"")
    return None


def pp_model_files(ws, model=None):
    """(model name, [(FTYPE, Path, PNAME)]) of the GWF model (the first one, or `model`)."""
    ws = Path(ws)
    for name, _, lines in pp_blocks(ws / "mfsim.nam"):
        if name != "MODELS":
            continue
        for l in lines:
            t = l.split()
            if len(t) >= 2 and t[0].upper() == "GWF6":
                mname = t[2] if len(t) > 2 else Path(t[1]).stem
                if model and mname.upper() != model.upper():
                    continue
                pk, cnt = [], {}
                for n2, _, ls in pp_blocks(ws / t[1]):
                    if n2 != "PACKAGES":
                        continue
                    for x in ls:
                        r = x.split()
                        if len(r) >= 2:
                            ft = r[0].upper()
                            cnt[ft] = cnt.get(ft, 0) + 1
                            pn = (r[2] if len(r) > 2 else f"{ft[:-1]}-{cnt[ft]}").strip("'\"").upper()
                            pk.append((ft, ws / r[1].strip("'\""), pn))
                return mname, pk
    raise FileNotFoundError(f"no GWF6 model{' ' + model if model else ''} in {ws / 'mfsim.nam'}")


def pp_read_array(lines: list[str], i: int, shape: tuple, ws: Path, layered: bool = False):
    """Read one MF6 array whose control record starts at lines[i]. Returns (array, next index).
    Handles CONSTANT, INTERNAL [FACTOR f] and OPEN/CLOSE fname [FACTOR f] (text), LAYERED."""
    n = int(np.prod(shape))
    nl = shape[0] if layered else 1
    per = n // nl
    parts = []
    for _ in range(nl):
        while i < len(lines) and not lines[i].split():
            i += 1
        t = lines[i].split()
        kind = t[0].upper()
        fac = 1.0
        if "FACTOR" in [x.upper() for x in t]:
            fac = float(t[[x.upper() for x in t].index("FACTOR") + 1])
        i += 1
        if kind == "CONSTANT":
            parts.append(np.full(per, float(t[1])))
        elif kind == "INTERNAL":
            vals = []
            while len(vals) < per:
                vals += [float(x) for x in lines[i].replace(",", " ").split()]
                i += 1
            parts.append(np.array(vals[:per]) * fac)
        elif kind in ("OPEN/CLOSE", "OPEN_CLOSE"):
            if any("BINARY" in x.upper() for x in t):
                raise NotImplementedError("binary OPEN/CLOSE arrays are not read")
            f = Path(ws) / t[1].strip("'\"")
            vals = np.array(f.read_text().replace(",", " ").split(), float)
            parts.append(vals[:per] * fac)
        else:
            raise ValueError(f"unknown array control record {lines[i - 1]!r}")
    return np.concatenate(parts).reshape(shape), i


PP_TWO_D = ("recharge", "irch", "surface", "rate", "depth", "ievt")


def _pp_named_arrays(lines, shape, ws, names):
    """{name: array} for 'name [LAYERED]' entries in a block; non-array lines are skipped."""
    out, i = {}, 0
    while i < len(lines):
        t = lines[i].split()
        if t and t[0].lower() in names:
            nm = t[0].lower()
            if len(t) > 1 and t[1].upper() == "TIMEARRAYSERIES":
                out[nm] = t[2]
                i += 1
                continue
            lay = len(t) > 1 and t[1].upper() == "LAYERED"
            sh = (1,) + tuple(shape[1:]) if nm in PP_TWO_D else shape     # RCHA/EVTA arrays: one layer
            out[nm], i = pp_read_array(lines, i + 1, sh, ws, layered=lay and nm not in PP_TWO_D)
            continue
        i += 1
    return out


# ------------------------------------------------------------------------------------ grid
def pp_grid_info(ws, model=None):
    """dict from the binary grid file: nlay, nrow, ncol, top (nrow,ncol), botm, idomain, delr, delc, ia, ja."""
    import flopy
    mname, pk = pp_model_files(ws, model)
    dis = next((p for ft, p, _ in pk if ft == "DIS6"), None)
    if dis is None:
        raise NotImplementedError("props-builder readers need a DIS grid")
    g = Path(ws) / f"{dis.name}.grb"
    if not g.exists():
        g = Path(ws) / f"{mname}.dis.grb"
    gf = flopy.mf6.utils.MfGrdFile(str(g), verbose=False)
    nl, nr, nc = gf.nlay, gf.nrow, gf.ncol
    top = np.asarray(gf.top, float).reshape(nr, nc)
    botm = np.asarray(gf.bot, float).reshape(nl, nr, nc)
    idom = np.asarray(gf.idomain, int).reshape(nl, nr, nc)
    return dict(nlay=nl, nrow=nr, ncol=nc, top=top, botm=botm, idomain=idom, delr=np.asarray(gf.delr, float),
                delc=np.asarray(gf.delc, float), ia=np.asarray(gf.ia, int), ja=np.asarray(gf.ja, int), name=mname)


def _pp_cell_top(g):
    return np.concatenate([g["top"][None], g["botm"][:-1]], axis=0)


def _pp_griddata(path, g, names):
    shape = (g["nlay"], g["nrow"], g["ncol"])
    for name, _, lines in pp_blocks(path):
        if name == "GRIDDATA":
            return _pp_named_arrays(lines, shape, Path(path).parent, names)
    return {}


def _pp_period_lists(path):
    """{kper (0-based): [token rows]} of PERIOD blocks (list input)."""
    out = {}
    for name, hdr, lines in pp_blocks(path):
        if name == "PERIOD" and hdr:
            out[int(hdr[0]) - 1] = [l.split() for l in lines if l.split()]
    return out


def _pp_nper(ws):
    for name, _, lines in pp_blocks(Path(ws) / "mfsim.nam"):
        if name == "TIMING":
            for l in lines:
                t = l.split()
                if t and t[0].upper() == "TDIS6":
                    tdis = Path(ws) / t[1]
                    for n2, _, ls in pp_blocks(tdis):
                        if n2 == "DIMENSIONS":
                            for x in ls:
                                y = x.split()
                                if y and y[0].upper() == "NPER":
                                    return int(y[1])
    return 1


# ------------------------------------------------------------------------------------ TVK / TVS
def _pp_settings(path, g, keys):
    """{kper: [((l, r, c) 0-based, KEY, value)]} of a TVK/TVS file (numeric values only)."""
    out = {}
    for kper, rows in _pp_period_lists(path).items():
        lst = []
        for t in rows:
            if len(t) >= 5 and t[3].lower() in keys:
                try:
                    lst.append(((int(t[0]) - 1, int(t[1]) - 1, int(t[2]) - 1), t[3].lower(), float(t[4])))
                except ValueError:
                    lst.append(((int(t[0]) - 1, int(t[1]) - 1, int(t[2]) - 1), t[3].lower(), None))  # time series
        out[kper] = lst
    return out


def tvk_tvs_inputs(ws, model=None):
    """Raw inputs: dict with npf, sto paths, tvk/tvs paths, their settings, STO period flags and options."""
    mname, pk = pp_model_files(ws, model)
    g = pp_grid_info(ws, model)
    npf = next((p for ft, p, _ in pk if ft == "NPF6"), None)
    sto = next((p for ft, p, _ in pk if ft == "STO6"), None)
    d = dict(g=g, npf=npf, sto=sto, tvk=pp_filein(npf, "TVK6") if npf else None, tvs=pp_filein(sto, "TVS6") if sto else None)
    d["npf_opt"] = pp_options(npf) if npf else {}
    d["sto_opt"] = pp_options(sto) if sto else {}
    d["tvs_opt"] = pp_options(d["tvs"]) if d["tvs"] else {}
    d["tvk_set"] = _pp_settings(d["tvk"], g, ("k", "k22", "k33")) if d["tvk"] else {}
    d["tvs_set"] = _pp_settings(d["tvs"], g, ("ss", "sy")) if d["tvs"] else {}
    sto_per = {}
    if sto:
        for name, hdr, lines in pp_blocks(sto):
            if name == "PERIOD" and hdr:
                words = " ".join(lines).upper()
                sto_per[int(hdr[0]) - 1] = "STEADY" if "STEADY" in words else "TRANSIENT"
    d["sto_period"] = sto_per
    d["nper"] = _pp_nper(ws)
    return d


def props_in_effect(ws, kper, model=None, _d=None):
    """Hydraulic properties MF6 uses in stress period kper (0-based); see the module docstring."""
    d = _d or tvk_tvs_inputs(ws, model)
    g = d["g"]
    shape = (g["nlay"], g["nrow"], g["ncol"])
    npf = _pp_griddata(d["npf"], g, ("icelltype", "k", "k22", "k33")) if d["npf"] else {}
    k = np.broadcast_to(npf.get("k", 1.0), shape).astype(float).copy()
    o = d["npf_opt"]
    k22 = npf["k22"] * (k if "K22OVERK" in o else 1.0) if "k22" in npf else k.copy()
    k33 = npf["k33"] * (k if "K33OVERK" in o else 1.0) if "k33" in npf else k.copy()
    out = dict(k=k, k22=np.asarray(k22, float).copy(), k33=np.asarray(k33, float).copy(),
               icelltype=np.broadcast_to(npf.get("icelltype", 0), shape).astype(int))
    k22_set = np.zeros(shape, bool)               # cells whose k22 TVK sets itself
    for p in sorted(x for x in d["tvk_set"] if x <= kper):
        for cell, key, v in d["tvk_set"][p]:
            if v is None:
                continue
            if key == "k22" and "K22OVERK" in o:
                v = v * out["k"][cell]
            if key == "k33" and "K33OVERK" in o:
                v = v * out["k"][cell]
            out[key][cell] = v
            if key == "k22":
                k22_set[cell] = True
    if "k22" not in npf:
        # NPF without K22: MF6 uses K for the y direction, so a TVK change of k changes it too (tested on MF6
        # 6.8.1: TVK k 10 -> 0.1 in the middle of a 5-cell column, flow 250 -> 9.709 m3/d with k22 omitted);
        # K33 instead is a copy of K made once at the start (props-builder P2)
        out["k22"] = np.where(k22_set, out["k22"], out["k"])
    sto = _pp_griddata(d["sto"], g, ("iconvert", "ss", "sy")) if d["sto"] else {}
    out["ss"] = np.broadcast_to(sto.get("ss", 1e-5), shape).astype(float).copy()
    out["sy"] = np.broadcast_to(sto.get("sy", 0.15), shape).astype(float).copy()
    out["iconvert"] = np.broadcast_to(sto.get("iconvert", 0), shape).astype(int)
    out["tvs_applied"] = True
    for p in sorted(x for x in d["tvs_set"] if x <= kper):
        if p not in d["sto_period"]:          # MF6 6.8.1 ignores a TVS block without an STO block (P3)
            if p == kper:
                out["tvs_applied"] = False
            continue
        for cell, key, v in d["tvs_set"][p]:
            if v is not None:
                out[key][cell] = v
    return out


def tvs_intended(d, kper):
    """ss, sy as the TVS input intends (ignoring the STO-block rule): what the user wanted."""
    g = d["g"]
    shape = (g["nlay"], g["nrow"], g["ncol"])
    sto = _pp_griddata(d["sto"], g, ("iconvert", "ss", "sy")) if d["sto"] else {}
    ss = np.broadcast_to(sto.get("ss", 1e-5), shape).astype(float).copy()
    sy = np.broadcast_to(sto.get("sy", 0.15), shape).astype(float).copy()
    for p in sorted(x for x in d["tvs_set"] if x <= kper):
        for cell, key, v in d["tvs_set"][p]:
            if v is not None:
                (ss if key == "ss" else sy)[cell] = v
    return ss, sy


# ------------------------------------------------------------------------------------ array / grid packages
PP_GRID_ARRAYS = {"CHD6": ("head",), "WEL6": ("q",), "RIV6": ("stage", "cond", "rbot"), "GHB6": ("bhead", "cond"),
               "DRN6": ("elev", "cond")}
PP_RCH_ARRAYS = ("irch", "recharge")
PP_EVT_ARRAYS = ("ievt", "surface", "rate", "depth")


def pp_array_period_data(path, ftype, g):
    """{kper: {name: array}} with persistence filled in for kper 0..nper-1 of a READASARRAYS (RCH/EVT) or
    READARRAYGRID (CHD/WEL/RIV/GHB/DRN) package. Arrays not repeated in a later block keep their values."""
    names = PP_RCH_ARRAYS if ftype == "RCH6" else PP_EVT_ARRAYS if ftype == "EVT6" else PP_GRID_ARRAYS[ftype]
    shape = (g["nlay"], g["nrow"], g["ncol"])
    per = {}
    for name, hdr, lines in pp_blocks(path):
        if name == "PERIOD" and hdr:
            per[int(hdr[0]) - 1] = _pp_named_arrays(lines, shape, Path(path).parent, names)
    return per


def _pp_persist(per, kper):
    cur = {}
    for p in sorted(x for x in per if x <= kper):
        cur.update(per[p])
    return cur


def _pp_find_pkg(ws, package, model=None):
    mname, pk = pp_model_files(ws, model)
    for ft, p, pn in pk:
        if package.upper() in (pn, p.name.upper()):
            return ft, p, pn
    raise KeyError(f"package {package!r} not in {mname}: {[x[2] for x in pk]}")


def grid_decider(st, act):
    """Index of the array that decides which cells are boundaries (MF6 6.8.1, tested): the first array
    (head / q / stage / bhead / elev) unless it is 3.0e30 in every active cell, then the next one with data."""
    nod = st >= 0.99 * DNODATA
    for i in range(st.shape[0]):
        if (~nod[i] & act).any():
            return i
    return 0


def grid_cells(ws, package, kper=0, model=None):
    """Boundary cells of a grid package (READARRAYGRID) in stress period kper (0-based): cells where the
    deciding array (see grid_decider) is not 3.0e30 and idomain > 0. "partial": cells with some arrays at
    3.0e30 and others set (dropped if the deciding array is 3.0e30, else the 3.0e30 is used as a value, P12)."""
    g = pp_grid_info(ws, model)
    ft, p, pn = _pp_find_pkg(ws, package, model)
    if "READARRAYGRID" not in pp_options(p):
        raise ValueError(f"{pn} is not a READARRAYGRID package")
    a = _pp_persist(pp_array_period_data(p, ft, g), kper)
    names = [n for n in PP_GRID_ARRAYS[ft] if n in a]
    st = np.stack([a[n] for n in names])
    nod = st >= 0.99 * DNODATA
    actd = g["idomain"] > 0
    i = grid_decider(st, actd)
    act = ~nod[i] & actd
    part = actd & (~nod).any(axis=0) & nod.any(axis=0)
    cells = [tuple(int(x) for x in c) for c in np.argwhere(act)]
    return {"cells": cells, "values": {n: a[n][act] for n in names}, "decider": names[i],
            "partial": [tuple(int(x) for x in c) for c in np.argwhere(part)]}


# ------------------------------------------------------------------------------------ OBS
PP_OBS_PKG_TYPES = {"CHD6": "chd", "WEL6": "wel", "RIV6": "riv", "GHB6": "ghb", "DRN6": "drn", "RCH6": "rch",
                 "EVT6": "evt"}


def obs_definitions(ws, model=None):
    """[{file, csv, binary, digits, ftype, pname, pkgfile, obs: [(NAME, type, [ids...])]}] for the model OBS
    (ftype "GWF") and every package OBS6 FILEIN."""
    mname, pk = pp_model_files(ws, model)
    srcs = [("GWF", p, pn, p) for ft, p, pn in pk if ft == "OBS6"]
    for ft, p, pn in pk:
        f = pp_filein(p, "OBS6") if ft not in ("OBS6", "DIS6", "OC6") else None
        if f is not None:
            srcs.append((ft, f, pn, p))
    out = []
    for ft, f, pn, pfile in srcs:
        digits = None
        op = pp_options(f)
        if "DIGITS" in op and op["DIGITS"]:
            digits = int(op["DIGITS"][0])
        for name, hdr, lines in pp_blocks(f):
            if name != "CONTINUOUS":
                continue
            u = [h.upper() for h in hdr]
            csv = Path(ws) / hdr[u.index("FILEOUT") + 1] if "FILEOUT" in u else None
            obs = [(t[0].upper(), t[1].lower(), t[2:]) for t in (l.split() for l in lines) if len(t) >= 3]
            out.append(dict(file=f, csv=csv, binary="BINARY" in u, digits=digits, ftype=ft, pname=pn,
                            pkgfile=pfile, obs=obs))
    return out


def _pp_in_scope(ftype, otype):
    """Model obs head / drawdown / flow-ja-face and the flow obs of CHD/WEL/RIV/GHB/DRN/RCH/EVT (list, array
    or grid input). Other packages' obs (MAW, SFR, LAK, UZF, CSUB, to-mvr, ...) belong to their skills."""
    if ftype == "GWF":
        return otype in ("head", "drawdown", "flow-ja-face")
    return PP_OBS_PKG_TYPES.get(ftype) == otype


def _pp_cellid(ids, g):
    try:
        l, r, c = (int(x) for x in ids[:3])
    except ValueError:
        return None, ids[3:]
    return (l - 1, r - 1, c - 1), ids[3:]


def obs_vs_output(ws, model=None, rtol=1e-6):
    """Compare every continuous OBS (text csv) with the binary output; see the module docstring."""
    import flopy
    import pandas as pd
    ws = Path(ws)
    g = pp_grid_info(ws, model)
    mname = g["name"]
    nl, nr, nc = g["nlay"], g["nrow"], g["ncol"]
    shape = (nl, nr, nc)
    hds = ws / f"{mname}.hds"
    cbcp = ws / f"{mname}.cbc"
    _, pk = pp_model_files(ws, model)
    oc = next((p for ft, p, _ in pk if ft == "OC6"), None)
    if oc is not None:
        for l in _pp_lines(oc):
            t = l.split()
            if len(t) >= 3 and t[1].upper() == "FILEOUT":
                if t[0].upper() == "HEAD":
                    hds = ws / t[2]
                if t[0].upper() == "BUDGET":
                    cbcp = ws / t[2]
    H = T = None
    if hds.exists():
        hf = flopy.utils.HeadFile(str(hds), precision="double")
        T = np.array(hf.get_times())
        H = hf.get_alldata()
    cb = None
    if cbcp.exists():
        try:
            cb = flopy.utils.CellBudgetFile(str(cbcp), precision="double")
        except Exception:                                  # noqa: BLE001
            cb = None
    ic = next((p for ft, p, _ in pk if ft == "IC6"), None)
    strt = _pp_griddata(ic, g, ("strt",)).get("strt") if ic else None
    if strt is not None:
        strt = np.broadcast_to(strt, shape)
    rows = []
    for od in obs_definitions(ws, model):
        if od["csv"] is None or od["binary"] or not od["csv"].exists():
            for nm, ot, ids in od["obs"]:
                if not _pp_in_scope(od["ftype"], ot):
                    continue
                rows.append(dict(name=nm, type=ot, csv=str(od["csv"]), ids=ids, n=0, max_err=np.nan, scale=np.nan,
                                 n_3e30=0, n_rows=0, digits=od["digits"], note="binary or missing csv: not compared"))
            continue
        df = pd.read_csv(od["csv"])
        cols = {c.upper(): c for c in df.columns}
        to = df[cols["TIME"]].to_numpy(float)
        for nm, ot, ids in od["obs"]:
            if not _pp_in_scope(od["ftype"], ot):
                continue
            v = df[cols[nm]].to_numpy(float) if nm in cols else None
            r = dict(name=nm, type=ot, csv=str(od["csv"]), ids=ids, n=0, max_err=np.nan, scale=np.nan,
                     n_3e30=int(np.sum(np.abs(v) >= 1e29)) if v is not None else 0, n_rows=len(to),
                     digits=od["digits"], note="")
            rows.append(r)
            if v is None:
                r["note"] = "column missing in csv"
                continue
            cell, rest = _pp_cellid(ids, g)
            ref = None
            if ot in ("head", "drawdown") and H is not None and cell is not None:
                tt, idx = _pp_common(to, T)
                hv = H[idx][:, cell[0], cell[1], cell[2]]
                ref = (tt, hv if ot == "head" else (strt[cell] - hv if strt is not None else None))
            elif ot == "flow-ja-face" and cb is not None and cell is not None:
                c2, _ = _pp_cellid(rest, g)
                if c2 is not None:
                    n = int(np.ravel_multi_index(cell, shape))
                    m = int(np.ravel_multi_index(c2, shape))
                    ia, ja = g["ia"], g["ja"]
                    pos = [k for k in range(ia[n], ia[n + 1]) if ja[k] == m]
                    if pos:
                        tb = np.array(cb.get_times())
                        tt, idx = _pp_common(to, tb)
                        recs = cb.get_data(text="FLOW-JA-FACE")
                        ref = (tt, np.array([np.asarray(recs[i]).ravel()[pos[0]] for i in idx]))
            elif od["ftype"] in PP_OBS_PKG_TYPES and ot == PP_OBS_PKG_TYPES[od["ftype"]] and cb is not None and cell is not None:
                n1 = int(np.ravel_multi_index(cell, shape)) + 1
                ref = _pp_pkg_series(cb, od["pname"], n1, to)
            if ref is None or ref[1] is None or len(ref[0]) == 0:
                r["note"] = "no matching binary output"
                continue
            tt, bv = ref
            ov = v[np.isin(to, tt)]
            keep = np.abs(ov) < 1e29                     # 3.0e30 rows: no boundary in that period (P21)
            if not keep.any():
                r["note"] = "every value is 3.0e30"
                continue
            err = np.abs(ov[keep] - bv[keep])
            r.update(n=int(keep.sum()), max_err=float(err.max()), scale=float(np.max(np.abs(bv[keep]))))
    return rows


def _pp_common(t_obs, t_bin):
    """times present in both (to 1e-9 relative) and the indices into t_bin."""
    tt, idx = [], []
    for i, t in enumerate(t_bin):
        j = np.argmin(np.abs(t_obs - t))
        if abs(t_obs[j] - t) <= 1e-9 * max(1.0, abs(t)):
            tt.append(t_obs[j])
            idx.append(i)
    return np.array(tt), idx


def _pp_pkg_series(cb, pname, node1, t_obs):
    ra = cb.recordarray
    tt, vals = [], []
    for i, rec in enumerate(ra):
        p2 = rec["paknam2"].decode().strip().upper() if isinstance(rec["paknam2"], bytes) else str(rec["paknam2"]).strip().upper()
        if p2 != pname.upper():
            continue
        t = float(rec["totim"])
        j = np.argmin(np.abs(t_obs - t))
        if abs(t_obs[j] - t) > 1e-9 * max(1.0, abs(t)):
            continue
        d = cb.get_record(i)
        q = float(np.sum(d["q"][d["node"] == node1]))
        tt.append(t_obs[j])
        vals.append(q)
    return np.array(tt), np.array(vals)


# ============================================================================ CHF / OLF (EXPERIMENTAL, chf-builder/tools_chf.py, olf-builder/tools_olf.py)
_SW = {}


def _sw(kind: str):
    """tools_chf / tools_olf, loaded once from the skill folder (the readers live there with their tests)."""
    if kind not in _SW:
        import importlib.util
        p = Path(__file__).resolve().parents[1] / f"{kind}-builder" / f"tools_{kind}.py"
        spec = importlib.util.spec_from_file_location(f"_tools_{kind}", p)
        m = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = m
        spec.loader.exec_module(m)
        _SW[kind] = m
    return _SW[kind]


def chf_stage(ws_or_file, cell=None, time=None):
    return _sw("chf").chf_stage(ws_or_file, cell=cell, time=time)


def chf_depth(ws, cell=None, time=None):
    return _sw("chf").chf_depth(ws, cell=cell, time=time)


def chf_face_flow(ws, cell_from: int, cell_to: int, time=None):
    return _sw("chf").chf_face_flow(ws, cell_from, cell_to, time=time)


def chf_budget(ws, time=None) -> dict:
    return _sw("chf").chf_budget(ws, time=time)


def chf_exchange(ws, model: str = "gwf", into: str = "aquifer", time="last"):
    return _sw("chf").exchange_flow(ws, model=model, into=into, time=time)


def olf_stage(ws_or_file, time=None, cell=None, name=None):
    return _sw("olf").olf_stage(ws_or_file, time=time, cell=cell, name=name)


def olf_depth(ws_or_file, time=None, cell=None, name=None):
    return _sw("olf").olf_depth(ws_or_file, time=time, cell=cell, name=name)


def olf_outflow(ws_or_file, time=None, package=None, name=None):
    return _sw("olf").olf_outflow(ws_or_file, time=time, package=package, name=name)


def olf_exchange(ws_or_file, time=None, into="olf", name=None, exchange="OLF-GWF_1"):
    return _sw("olf").olf_exchange(ws_or_file, time=time, into=into, name=name, exchange=exchange)


def olf_volumes(ws_or_file, name=None):
    return _sw("olf").olf_volumes(ws_or_file, name=name)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("file"); ap.add_argument("grb"); ap.add_argument("x", type=float); ap.add_argument("y", type=float)
    ap.add_argument("--text", default="HEAD"); ap.add_argument("--time", type=float); ap.add_argument("--layer", type=int, default=0)
    a = ap.parse_args()
    print(value_at(a.file, a.grb, a.x, a.y, a.text, a.time, layer=a.layer))
