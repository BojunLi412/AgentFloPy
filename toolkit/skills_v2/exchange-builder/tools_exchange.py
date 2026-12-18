"""Read a MODFLOW 6 simulation with several models joined by exchanges (GWF-GWF, GWT-GWT, GWE-GWE).
Tested on MF6 6.8.1 / flopy 3.11.0. Used by scripts/check_exchange.py.
The readers and parsers live in skills_v2/tools/mf6_read.py (sim_layout, value_at_sim, model_at,
exchange_flows, Geom, ...) and are re-exported here under their old names; the geometry helpers
shared_face and plan_overlap of check_exchange.py are defined here.

Every model has its OWN name, list, head/concentration/temperature, budget and .grb file. A value at
(x, y) must come from the model whose ACTIVE cell holds (x, y): mf6_read.value_at on one model's file
leaves out that model's inactive cells (the parent cells under an LGR child hold 1e30; inside them it
returns the marker), so next to the child it extrapolates from the parent only and cannot see the
neighbouring model (exchange-builder P8).

Coordinates: world x, y (y up), from the XORIGIN/YORIGIN stored in each .grb (exchange-builder P9).
Numbering: cellids 0-based tuples (flopy style); node numbers in budget records 1-based (MF6 style).

  sim_layout(ws)                       -> {"models": {NAME: Model}, "exchanges": [Exchange], "solutions": [...]}
  value_at_sim(ws, x, y, text="HEAD", time=None, layer=0, z=None)
                                       -> value at (x, y), piecewise-linear on the Delaunay triangulation of
                                          the active, wet cell centres of ALL models of that type (exact at
                                          centres, continuous across interfaces); text HEAD | CONCENTRATION |
                                          TEMPERATURE
  model_at(ws, x, y, layer=0, mtype="GWF6") -> (model name, 0-based cellid) of the active cell holding (x, y)
  exchange_flows(ws, exchange=0, time=None) -> dict q (per row, + = model 1 -> model 2), node1, node2 (1-based),
                                          total, model1, model2, from model 1's budget file (exchange SAVE_FLOWS)
Usage:
    import sys; sys.path.insert(0, "<repo>/skills_v2/exchange-builder"); from tools_exchange import *
    h  = value_at_sim("ws", 690.0, 1050.0)                      # LGR: between parent and child centres
    c  = value_at_sim("ws", 760.0, 500.0, text="CONCENTRATION", time=1500.0)
    m, cid = model_at("ws", 1050.0, 1050.0)                    # ("gwf_c", (0, 17, 17))
    q  = exchange_flows("ws")["total"]                          # m3/d from model 1 into model 2
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from mf6_read import (DRY, EX_MTYPE_OF as MTYPE_OF, EX_OUTKEY as OUTKEY, Exchange, Geom,  # noqa: E402,F401
                      SimModel as Model, _block, _delaunay, _ex_area as _area, _ex_geom_cached as _geom_cached,
                      _ex_hfile as _hfile, _ex_layer_pick as _layer_pick, _ex_ndim as _ndim,
                      _ex_out_file as _out_file, _ex_points as _points, _ex_read_exchange as _read_exchange,
                      _read_lines as _lines, _strip, _unq, exchange_flows, exchange_records, geom, lst_balance,
                      model_at, model_values, sim_coupled as coupled, sim_layout, value_at_sim)


# ------------------------------------------------------------------------------------------ geometry
def shared_face(p1, p2, tol=1e-6):
    """(length, midpoint, unit normal pointing out of p1) of the common edge of two polygons, or None."""
    best = None
    for a, b in zip(p1, np.roll(p1, -1, axis=0)):
        d = b - a
        L = float(np.hypot(*d))
        if L < tol:
            continue
        u = d / L
        nrm = np.array([u[1], -u[0]])
        for c, e in zip(p2, np.roll(p2, -1, axis=0)):
            # collinear: both ends of edge c-e on the line of a-b
            if abs((c - a) @ nrm) > tol * max(1.0, L) or abs((e - a) @ nrm) > tol * max(1.0, L):
                continue
            s0, s1 = sorted([(c - a) @ u, (e - a) @ u])
            lo, hi = max(0.0, s0), min(L, s1)
            if hi - lo > tol:
                mid = a + u * 0.5 * (lo + hi)
                w = hi - lo
                if best is None or w > best[0]:
                    best = (w, mid, nrm)
    if best is None:
        return None
    w, mid, nrm = best
    cen = np.asarray(p1, float).mean(axis=0)
    if (mid - cen) @ nrm < 0:
        nrm = -nrm
    return w, mid, nrm


def plan_overlap(p1, p2):
    """Area of the intersection of two convex polygons (Sutherland-Hodgman)."""
    def clip(subject, a, b):
        out = []
        n = np.array([a[1] - b[1], b[0] - a[0]])
        for i in range(len(subject)):
            P, Q = subject[i], subject[(i + 1) % len(subject)]
            dp, dq = (P - a) @ n, (Q - a) @ n
            if dp >= 0:
                out.append(P)
            if dp * dq < 0:
                out.append(P + (Q - P) * dp / (dp - dq))
        return out
    poly = [np.asarray(v, float) for v in p1]
    q = np.asarray(p2, float)
    if _signed(q) < 0:
        q = q[::-1]
    if _signed(np.array(poly)) < 0:
        poly = poly[::-1]
    for a, b in zip(q, np.roll(q, -1, axis=0)):
        if not poly:
            return 0.0
        poly = clip(poly, a, b)
    return _area(np.array(poly)) if len(poly) >= 3 else 0.0


def _signed(p):
    return 0.5 * (np.dot(p[:, 0], np.roll(p[:, 1], -1)) - np.dot(np.roll(p[:, 0], -1), p[:, 1]))
