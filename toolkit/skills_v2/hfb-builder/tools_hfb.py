"""Read and place MODFLOW 6 HFB (horizontal flow barrier) data. Tested on MF6 6.8.1 / flopy 3.11.0.
The readers (hfb_flows, read_hfb, the face-geometry Grid) live in skills_v2/tools/mf6_read.py and are
re-exported here; the barrier-placing helpers (barriers_along_line, pairs_along_line, barrier_chains,
staircase_audit, hydchr_of, the superseded staircase_factor) are defined here.
Tests: skills_v2/hfb-builder/scripts/selftest.py (every template mode), test_tools_hfb.py and
test_staircase.py (diagonal / curved / closed faults against analytic and aligned-grid truths).

HFB writes NO budget term: its effect is inside FLOW-JA-FACE. These helpers pair the HFB input
with heads and FLOW-JA-FACE to give, for every barrier, the flow through it, the head drop across
it and the hydraulic characteristic MF6 actually applied (back-calculated from the flow).

Numbering: cellids are 0-based (flopy input style: (k, i, j) on DIS, (k, icell2d) on DISV);
`node` is the 0-based position in the flattened grid (node + 1 is the MF6 node number).

Index: function -> returns
  read_hfb(ws, model=None, kper=None)       -> [dict(cellid1, cellid2, node1, node2, hydchr, period)] of the
                                               barriers active in stress period kper (1-based; None = last
                                               PERIOD block; blocks carry over like MF6)
  hfb_flows(ws, time=None, model=None)      -> one dict per barrier: q (m3/d, + = cell1 -> cell2), h1, h2,
                                               dh = h1 - h2, vertical, width (face length; plan area if
                                               vertical), thk (face height used by HFB), c_aq (cell-to-cell
                                               conductance without the barrier), c_eff (q / dh), hydchr_eff
                                               (back-calculated; for hydchr < 0: the multiplier c_eff/c_aq),
                                               wall_drop = q / (hydchr * area) (head drop inside the wall),
                                               adjacent, active
  barriers_along_line(grb, xy, hydchr, layers=(0,), closed=False, world=False, report=False)
                                            -> [(cellid1, cellid2, hydchr_face)] HFB rows for one trace or a
                                               list of traces (faults, walls, closed outlines): the complete
                                               staircase, hydchr_face = hydchr x |n_trace . n_face| of the
                                               local trace segment (DIS, trace at angle a to x: x-faces
                                               x |sin a|, y-faces x |cos a|; details.md P5). report=True ->
                                               (rows, per-trace face/weighted/trace lengths)
  pairs_along_line(grb, xy, layers=(0,))    -> [((cellid1), (cellid2), face_length)]: the same faces, no hydchr
  staircase_audit(grid, barriers)           -> per barrier piece: face length / weighted length and whether the
                                               hydchr are uniform, per-face weighted, or miss a face family
                                               (used by check_hfb)
  staircase_factor(grb, pairs)              -> SUPERSEDED (uniform chord factor; NaN for closed / several /
                                               holed barriers; too tight on curves). Kept for old scripts.
  barrier_chains(grid, barriers)            -> connected pieces of barrier faces per layer (gaps = leaks)
  hydchr_of(k_wall, b_wall, k_units="m/d")  -> K_wall / b_wall in 1/d (k_units "m/s" or "cm/s" converted)

Usage:
    import sys; sys.path.insert(0, "<repo>/skills_v2/hfb-builder"); from tools_hfb import *
    for b in hfb_flows("ws"): print(b["cellid1"], b["cellid2"], b["q"], b["dh"], b["hydchr_eff"])
    rows = barriers_along_line("ws/gwf.dis.grb", [(0, 0), (500, 500)], hydchr_of(1e-3, 0.5), layers=(0, 1))
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data={0: rows}, maxhfb=len(rows))
Command line:
    python tools_hfb.py WS [--model gwf] [--time T]      (prints one line per barrier)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

DRY = 1e29
__all__ = ["read_hfb", "hfb_flows", "barriers_along_line", "pairs_along_line", "staircase_audit", "staircase_factor",
           "barrier_chains", "hydchr_of", "Grid", "model_files"]


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from mf6_read import HfbGrid as Grid  # noqa: E402
from mf6_read import _hfb_grb as _grb  # noqa: E402,F401
from mf6_read import _hfb_npf as _npf  # noqa: E402,F401
from mf6_read import _hfb_period_of as _period_of  # noqa: E402,F401
from mf6_read import hfb_flows, read_hfb  # noqa: E402,F401
from mf6_read import hfb_model_files as model_files  # noqa: E402,F401


# ============================================================================ placing barriers
# A barrier face is every horizontal connection whose centre-to-centre segment crosses the trace an ODD number
# of times. The trace is shifted by 1e-7 x the grid extent along a fixed oblique direction before the test,
# so a trace through cell centres, vertices or along a row of centres still gives one closed, leak-free set
# of faces (the old strict test skipped the centre's connections: a hole, details.md P5).
_SHIFT_DIR = np.array([0.6180339887498949, 0.7861513777574233])     # not parallel to x, y or 45 deg


def _as_traces(xy):
    """One polyline [(x, y), ...] or a list of polylines -> list of (n, 2) float arrays."""
    try:
        a = np.asarray(xy, dtype=float)
        if a.ndim == 2 and a.shape[1] == 2:
            return [a]
    except (ValueError, TypeError):
        pass
    out = []
    for tr in xy:
        a = np.asarray(tr, dtype=float)
        if a.ndim != 2 or a.shape[1] != 2:
            raise ValueError("a trace is a list of (x, y) points; several traces: a list of such lists")
        out.append(a)
    return out


def _plan(g):
    """Plan geometry of one layer: centres X, Y (ncpl), horizontal neighbour pairs r1 < r2 and their face
    end points F (n, 4: x1, y1, x2, y2). DIS from delr/delc, DISV from the shared cell edges."""
    if g.type == "DIS":
        nr, nc = g.nrow, g.ncol
        xe = np.r_[0.0, np.cumsum(g.delr)]
        ye = float(np.sum(g.delc)) - np.r_[0.0, np.cumsum(g.delc)]          # row edges, north -> south
        X = np.tile(0.5 * (xe[:-1] + xe[1:]), nr)
        Y = np.repeat(0.5 * (ye[:-1] + ye[1:]), nc)
        idx = np.arange(nr * nc).reshape(nr, nc)
        i1, j1 = np.repeat(np.arange(nr), nc - 1), np.tile(np.arange(nc - 1), nr)
        i2, j2 = np.repeat(np.arange(nr - 1), nc), np.tile(np.arange(nc), nr - 1)
        r1 = np.r_[idx[:, :-1].ravel(), idx[:-1, :].ravel()]
        r2 = np.r_[idx[:, 1:].ravel(), idx[1:, :].ravel()]
        F = np.r_[np.c_[xe[j1 + 1], ye[i1 + 1], xe[j1 + 1], ye[i1]],          # x-faces (normal along x)
                  np.c_[xe[j2], ye[i2 + 1], xe[j2 + 1], ye[i2 + 1]]]          # y-faces (normal along y)
        return X, Y, r1, r2, F
    X, Y = np.asarray(g.xc, float), np.asarray(g.yc, float)
    edges = {}
    for r, iv in enumerate(g.iverts):
        iv = [int(v) for v in iv]
        if len(iv) > 1 and iv[0] == iv[-1]:
            iv = iv[:-1]
        for a, b in zip(iv, iv[1:] + iv[:1]):
            if a != b:
                edges.setdefault((min(a, b), max(a, b)), []).append(r)
    rr = [(min(c), max(c), e) for e, c in edges.items() if len(c) == 2]
    r1 = np.array([x[0] for x in rr], int)
    r2 = np.array([x[1] for x in rr], int)
    V = np.asarray(g.verts, float)
    F = np.array([[V[e[0], 0], V[e[0], 1], V[e[1], 0], V[e[1], 1]] for _, _, e in rr], float).reshape(-1, 4)
    return X, Y, r1, r2, F


def _to_local(g, tr):
    """World (xorigin, yorigin, angrot from the .grb) -> model-local coordinates."""
    gg = g.g
    x0, y0 = float(gg.xorigin or 0.0), float(gg.yorigin or 0.0)
    a = np.radians(float(gg.angrot or 0.0))
    dx, dy = tr[:, 0] - x0, tr[:, 1] - y0
    return np.c_[dx * np.cos(a) + dy * np.sin(a), -dx * np.sin(a) + dy * np.cos(a)]


def _clip_len(a, b, lo, hi):
    """Length of segment a-b inside the box lo..hi (Liang-Barsky)."""
    d = b - a
    t0, t1 = 0.0, 1.0
    for p, q in ((-d[0], a[0] - lo[0]), (d[0], hi[0] - a[0]), (-d[1], a[1] - lo[1]), (d[1], hi[1] - a[1])):
        if p == 0:
            if q < 0:
                return 0.0
            continue
        r = q / p
        if p < 0:
            t0 = max(t0, r)
        else:
            t1 = min(t1, r)
        if t0 > t1:
            return 0.0
    return float(np.hypot(*d) * (t1 - t0))


def _trace_faces(g, traces, closed=False, world=False):
    """Core of the placing helpers. -> (plan, faces, info): faces = {pair index: [(trace, weight, left)]} for
    the plan pairs crossed an odd number of times by a trace; weight = |n_trace . n_face| of the trace
    segment(s) that cross it; left = True if plan cell r1 lies left of the trace."""
    X, Y, r1, r2, F = _plan(g)
    P, Q = np.c_[X[r1], Y[r1]], np.c_[X[r2], Y[r2]]
    fl = np.hypot(F[:, 2] - F[:, 0], F[:, 3] - F[:, 1])
    nf = np.c_[-(F[:, 3] - F[:, 1]), F[:, 2] - F[:, 0]] / np.where(fl > 0, fl, 1.0)[:, None]
    allx = np.r_[F[:, 0], F[:, 2]] if F.size else X
    ally = np.r_[F[:, 1], F[:, 3]] if F.size else Y
    lo, hi = np.array([allx.min(), ally.min()]), np.array([allx.max(), ally.max()])
    ext = float(max(hi - lo))
    shift = 1e-7 * ext * _SHIFT_DIR
    pmin, pmax = np.minimum(P, Q), np.maximum(P, Q)
    faces, info = {}, []
    for it, tr in enumerate(_as_traces(traces)):
        tr = _to_local(g, tr) if world else tr.copy()
        if len(tr) < 2:
            raise ValueError(f"trace {it}: needs at least two points")
        is_closed = bool(np.allclose(tr[0], tr[-1], atol=1e-9 * ext))
        if closed and not is_closed:
            tr = np.r_[tr, tr[:1]]
            is_closed = True
        trs = tr + shift
        cnt = np.zeros(len(r1), int)
        wsum = np.zeros(len(r1))
        left = np.zeros(len(r1), bool)
        first = np.full(len(r1), -1)
        near = set()
        for s in range(len(trs) - 1):
            A, B = trs[s], trs[s + 1]
            AB = B - A
            L = float(np.hypot(*AB))
            if L == 0:
                continue
            slo, shi = np.minimum(A, B), np.maximum(A, B)
            c = np.nonzero((pmax[:, 0] >= slo[0]) & (pmin[:, 0] <= shi[0]) &
                           (pmax[:, 1] >= slo[1]) & (pmin[:, 1] <= shi[1]))[0]
            if not c.size:
                continue
            p, q = P[c], Q[c]
            op = AB[0] * (p[:, 1] - A[1]) - AB[1] * (p[:, 0] - A[0])
            oq = AB[0] * (q[:, 1] - A[1]) - AB[1] * (q[:, 0] - A[0])
            pq = q - p
            oa = pq[:, 0] * (A[1] - p[:, 1]) - pq[:, 1] * (A[0] - p[:, 0])
            ob = pq[:, 0] * (B[1] - p[:, 1]) - pq[:, 1] * (B[0] - p[:, 0])
            hit = ((op > 0) != (oq > 0)) & ((oa > 0) != (ob > 0))
            k = c[hit]
            if not k.size:
                continue
            ns = np.array([-AB[1], AB[0]]) / L                          # unit normal of this trace segment
            cnt[k] += 1
            wsum[k] += np.abs(nf[k] @ ns)
            new = first[k] < 0
            first[k[new]] = s
            left[k[new]] = op[hit][new] > 0
            tol = 1e-6 * ext
            for arr, cells in ((op[hit], r1[k]), (oq[hit], r2[k])):
                near.update(int(x) for x in cells[np.abs(arr) / L < tol])
        sel = np.nonzero(cnt % 2 == 1)[0]
        w = wsum[sel] / cnt[sel]
        trimmed = 0
        if not is_closed and sel.size:
            # open ends: a face crossed by the first (last) segment may stick out beyond the trace end; keep only
            # the part of its projection onto that segment that lies inside the trace (weight x fraction), drop
            # it if nothing is inside. The weighted length then never overshoots the trace end.
            segs = [s for s in range(len(trs) - 1) if np.hypot(*(trs[s + 1] - trs[s])) > 0]

            def inside(pt, tol=1e-6 * ext):                # an end on or beyond the grid edge is not clipped
                return bool(np.all(pt > lo + tol) and np.all(pt < hi - tol))
            for s, bound in ((segs[0], "start"), (segs[-1], "end")):
                if not inside(trs[s] if bound == "start" else trs[s + 1]):
                    continue
                m = np.nonzero(first[sel] == s)[0]
                if not m.size:
                    continue
                A, B = trs[s], trs[s + 1]
                L = float(np.hypot(*(B - A)))
                t = (B - A) / L
                f = F[sel[m]]
                s1 = (f[:, 0] - A[0]) * t[0] + (f[:, 1] - A[1]) * t[1]
                s2 = (f[:, 2] - A[0]) * t[0] + (f[:, 3] - A[1]) * t[1]
                a_, b_ = np.minimum(s1, s2), np.maximum(s1, s2)
                lo_, hi_ = (0.0, np.inf) if bound == "start" else (-np.inf, L)
                ov = np.clip(np.minimum(b_, hi_) - np.maximum(a_, lo_), 0.0, None)
                frac = np.where(b_ > a_, ov / np.where(b_ > a_, b_ - a_, 1.0), ((a_ >= lo_) & (a_ <= hi_)) * 1.0)
                w[m] *= frac
                trimmed += int((frac < 1).sum())
            keep = w > 1e-12
            sel, w = sel[keep], w[keep]
        for kk, ww, lf in zip(sel, w, left[sel]):
            faces.setdefault(int(kk), []).append((it, float(ww), bool(lf)))
        tlen = sum(_clip_len(tr[s], tr[s + 1], lo, hi) for s in range(len(tr) - 1))
        info.append(dict(trace=it, closed=is_closed, faces=int(sel.size), face_length=float(fl[sel].sum()),
                         effective_length=float((fl[sel] * w).sum()), trace_length=float(tlen),
                         centres_on_trace=len(near), end_faces_trimmed=trimmed, shift=float(np.hypot(*shift))))
    return (X, Y, r1, r2, F, fl), faces, info


def _layer_list(g, layers, ntr):
    if layers is None:
        return [list(range(g.nlay))] * ntr
    layers = list(layers)
    if layers and all(np.ndim(x) == 0 for x in layers):
        return [[int(x) for x in layers]] * ntr
    if len(layers) != ntr:
        raise ValueError(f"layers: one list for all traces or one per trace ({ntr} traces)")
    return [[int(x) for x in ly] for ly in layers]


def barriers_along_line(grb, xy, hydchr, layers=(0,), closed=False, world=False, report=False):
    """HFB stress-period rows for a fault / wall trace on a DIS or DISV grid, with PER-FACE hydraulic
    characteristics (details.md P5; ModelMuse 'distribute conductivity among all sections').

    xy:      one trace [(x, y), ...] or a list of traces (several faults in one call). A trace whose last
             point equals its first (or closed=True) is a closed outline. Coordinates are model-local (DIS:
             origin at the lower-left corner of the grid) unless world=True (xorigin/yorigin/angrot of the .grb).
    hydchr:  K_fault / b_fault in 1/T (>= 0; 0 = impermeable), one value or one per trace. Negative
             multipliers (P1) cannot be weighted: ValueError.
    layers:  0-based layers for all traces, a list per trace, or None (all layers). Cells with idomain <= 0
             in a layer get no barrier there (P11).
    Faces:   every horizontal connection whose centre-to-centre segment crosses the trace an odd number of
             times (closed staircase, no hole when the trace passes through cell centres).
    Weight:  hydchr_face = hydchr x |n_trace . n_face|, n = unit normals, n_trace of the trace segment that
             crosses that face (local direction for curved / bent traces). DIS, trace at angle a to the x axis:
             x-faces (between columns, normal along x) x |sin a|, y-faces (between rows) x |cos a|. Sum of
             weight x face length = trace length (projected), so the staircase passes the true normal flux.
    Two traces crossing the same connection: barriers in series, one row (never a duplicate face, P4).
    -> [(cellid1, cellid2, hydchr_face)] ready for ModflowGwfhfb(stress_period_data={0: rows}); cellid1 is on
       the left of the (first) trace crossing that face. report=True -> (rows, info): one dict per trace with
       faces, face_length, effective_length (sum of weight x face length), trace_length (inside the grid),
       closed, centres_on_trace (cell centres within 1e-6 x extent of the trace, assigned to one side).
    ValueError if a trace crosses no connection (outside the grid? world vs local coordinates?)."""
    g = grb if isinstance(grb, Grid) else Grid(grb)
    trs = _as_traces(xy)
    hs = [float(hydchr)] * len(trs) if np.ndim(hydchr) == 0 else [float(h) for h in hydchr]
    if len(hs) != len(trs):
        raise ValueError(f"hydchr: one value or one per trace ({len(trs)} traces)")
    for h in hs:
        if not np.isfinite(h) or h < 0:
            raise ValueError(f"hydchr {h}: need a finite K/b >= 0 (a negative multiplier cannot be weighted, P1)")
    lays = _layer_list(g, layers, len(trs))
    (X, Y, r1, r2, F, fl), faces, info = _trace_faces(g, trs, closed=closed, world=world)
    for d in info:
        if d["faces"] == 0:
            raise ValueError(f"trace {d['trace']} crosses no cell connection: outside the grid, shorter than a "
                             "cell, or in world coordinates (DIS coordinates are local: pass world=True)")
    rows = []
    idom = np.asarray(g.idomain).ravel()
    for kk in sorted(faces):
        hit = faces[kk]
        lf = hit[0][2]
        a, b = (r1[kk], r2[kk]) if lf else (r2[kk], r1[kk])
        for k in sorted({ly for it, _, _ in hit for ly in lays[it]}):
            parts = [hs[it] * w for it, w, _ in hit if k in lays[it]]
            na, nb = k * g.ncpl + a, k * g.ncpl + b
            if idom[na] <= 0 or idom[nb] <= 0:
                continue
            h = 0.0 if any(x == 0 for x in parts) else 1.0 / sum(1.0 / x for x in parts)
            rows.append((g.cellid(na), g.cellid(nb), float(h)))
    return (rows, info) if report else rows


def pairs_along_line(grb, xy, layers=(0,), closed=False, world=False):
    """Every horizontal connection whose centre-to-centre segment crosses the polyline xy (odd number of
    times; same faces as barriers_along_line) -> [(cellid1, cellid2, face_length)] for each layer in
    `layers` (None = all; cells with idomain <= 0 skipped). cellid1 is on the left of the line (walking from
    xy[0] to xy[-1]). The complete staircase on DIS, the edges on the line on a DISV grid built with the line
    as a constraint. Gives faces only: for the hydraulic characteristics use barriers_along_line (P5)."""
    g = grb if isinstance(grb, Grid) else Grid(grb)
    trs = _as_traces(xy)
    lays = _layer_list(g, layers, len(trs))
    (X, Y, r1, r2, F, fl), faces, info = _trace_faces(g, trs, closed=closed, world=world)
    idom = np.asarray(g.idomain).ravel()
    out = []
    for kk in sorted(faces):
        hit = faces[kk]
        a, b = (r1[kk], r2[kk]) if hit[0][2] else (r2[kk], r1[kk])
        for k in sorted({ly for it, _, _ in hit for ly in lays[it]}):
            na, nb = k * g.ncpl + a, k * g.ncpl + b
            if idom[na] > 0 and idom[nb] > 0:
                out.append((g.cellid(na), g.cellid(nb), float(fl[kk])))
    return out


def barrier_chains(grid, barriers, tol=1e-6):
    """Connected pieces of the horizontal barrier faces, per layer (faces joined at shared end points).
    -> [dict(layer, nfaces, face_length, ends (end points used by one face only), straight (distance
    between the two ends, nan if not 2), turns (direction changes x <-> y along the chain))]
    Many one-face pieces along a line = an incomplete staircase with gaps (details.md P5)."""
    g = grid
    faces = {}
    for b in barriers:
        n, m = b["node1"], b["node2"]
        if n is None or m is None or n // g.ncpl != m // g.ncpl or not g.connected(n, m):
            continue
        a, c = g.face_segment(n, m)
        faces.setdefault(n // g.ncpl, []).append((tuple(np.round(a, 6)), tuple(np.round(c, 6))))
    out = []
    for k, segs in sorted(faces.items()):
        parent = list(range(len(segs)))

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i
        at = {}
        for i, (a, c) in enumerate(segs):
            for p in (a, c):
                at.setdefault(p, []).append(i)
        for idx in at.values():
            for i in idx[1:]:
                parent[find(i)] = find(idx[0])
        groups = {}
        for i in range(len(segs)):
            groups.setdefault(find(i), []).append(i)
        for idx in groups.values():
            deg = {}
            for i in idx:
                for p in segs[i]:
                    deg[p] = deg.get(p, 0) + 1
            ends = [p for p, d in deg.items() if d == 1]
            length = sum(np.hypot(segs[i][1][0] - segs[i][0][0], segs[i][1][1] - segs[i][0][1]) for i in idx)
            straight = float(np.hypot(ends[0][0] - ends[1][0], ends[0][1] - ends[1][1])) if len(ends) == 2 else np.nan
            dirs = ["x" if abs(segs[i][0][0] - segs[i][1][0]) < tol else
                    "y" if abs(segs[i][0][1] - segs[i][1][1]) < tol else "o" for i in idx]
            out.append(dict(layer=k, nfaces=len(idx), face_length=float(length), ends=ends, straight=straight,
                            directions="".join(sorted(set(dirs)))))
    return out


def _order_chain(segs):
    """Order the faces of one connected piece. segs: [(p, q)] with rounded end-point tuples.
    -> (face order, vertex list, closed, branched)."""
    at = {}
    for i, (a, c) in enumerate(segs):
        at.setdefault(a, []).append(i)
        at.setdefault(c, []).append(i)
    if any(len(v) > 2 for v in at.values()):
        return list(range(len(segs))), None, False, True
    ends = [p for p, v in at.items() if len(v) == 1]
    closed = not ends
    v = ends[0] if ends else segs[0][0]
    order, verts, used = [], [v], set()
    while True:
        nxt = [i for i in at[v] if i not in used]
        if not nxt:
            break
        i = nxt[0]
        used.add(i)
        order.append(i)
        a, c = segs[i]
        v = c if a == v else a
        verts.append(v)
    return order, verts, closed, len(order) != len(segs)


def _pca(P):
    """Principal direction of points P (k, 2) -> (unit vector, rms and max distance from the fitted line)."""
    c = P - P.mean(0)
    sxx, syy, sxy = (c[:, 0] ** 2).mean(), (c[:, 1] ** 2).mean(), (c[:, 0] * c[:, 1]).mean()
    a = 0.5 * np.arctan2(2 * sxy, sxx - syy)
    d = np.array([np.cos(a), np.sin(a)])
    r = np.abs(c[:, 0] * d[1] - c[:, 1] * d[0])
    return d, float(np.sqrt((r ** 2).mean())), float(r.max())


def staircase_audit(grid, barriers, run_min=6, window=6, tol_uniform=1e-3):
    """Audit the hydraulic characteristics of every connected piece of horizontal barrier faces (per layer)
    against the per-face rule of details.md P5, without knowing the trace: the local trace direction is
    estimated from the chain itself (end-to-end chord for a straight chain, the run direction for runs of
    >= run_min collinear faces, otherwise the chord over +-window faces).
    barriers: dicts with node1, node2, hydchr (read_hfb). -> one dict per piece: layer, nfaces, face_length,
    effective_length (sum of w x length, w = |e_face . t_local|), ratio = face_length / effective_length (how
    much an UNSCALED staircase overstates the barrier length, 1.0 for a grid-aligned wall), pattern
    ('uniform', 'weighted', 'missing', 'other', 'impermeable', 'multiplier', 'nan'), hydchr_fault (fitted fault
    value), n_missing (faces of one family - x- or y-faces - left at the fault value while the other family is
    weighted), n_nan, closed, branched, ends (end points of open pieces)."""
    g = grid
    by_layer = {}
    for b in barriers:
        n, m = b.get("node1"), b.get("node2")
        if n is None or m is None or n // g.ncpl != m // g.ncpl or not g.connected(n, m):
            continue
        a, c = g.face_segment(n, m)
        by_layer.setdefault(n // g.ncpl, []).append(((tuple(np.round(a, 6)), tuple(np.round(c, 6))),
                                                    float(b.get("hydchr", np.nan))))
    out = []
    for k, items in sorted(by_layer.items()):
        segs = [s for s, _ in items]
        parent = list(range(len(segs)))

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i
        at = {}
        for i, (a, c) in enumerate(segs):
            for p in (a, c):
                at.setdefault(p, []).append(i)
        for idx in at.values():
            for i in idx[1:]:
                parent[find(i)] = find(idx[0])
        groups = {}
        for i in range(len(segs)):
            groups.setdefault(find(i), []).append(i)
        for idx in groups.values():
            sg = [segs[i] for i in idx]
            h = np.array([items[i][1] for i in idx])
            order, verts, closed, branched = _order_chain(sg)
            E = np.array([[c[0] - a[0], c[1] - a[1]] for a, c in sg], float)
            ln = np.hypot(E[:, 0], E[:, 1])
            e = E / np.where(ln > 0, ln, 1.0)[:, None]
            t = np.zeros_like(e)
            if branched or verts is None:
                t[:] = _pca(np.array([p for s in sg for p in s], float))[0]
            else:
                V = np.array(verts, float)
                nf_ = len(order)
                d0, rms0, mx0 = _pca(V)
                if not closed and rms0 <= 0.5 * ln.max() and mx0 <= 1.5 * ln.max():
                    t[:] = d0                                     # straight piece: one direction
                else:
                    eo = e[order]
                    run = np.ones(nf_, int)
                    j = 0
                    while j < nf_:
                        j2 = j
                        while j2 + 1 < nf_ and abs(abs(eo[j2 + 1] @ eo[j]) - 1) < 1e-9 and \
                                abs((V[j2 + 2, 0] - V[j, 0]) * eo[j][1] - (V[j2 + 2, 1] - V[j, 1]) * eo[j][0]) < 1e-6 * ln.max():
                            j2 += 1
                        run[j:j2 + 1] = j2 - j + 1
                        j = j2 + 1
                    Vc = V[:-1] if closed else V

                    def win(i0, i1):
                        if closed:
                            return Vc[np.arange(i0, i1 + 1) % nf_]
                        return V[max(0, i0):min(nf_, i1) + 1]
                    for pos, fi in enumerate(order):
                        if run[pos] >= run_min:                    # long grid-aligned run: its own direction
                            t[fi] = eo[pos]
                            continue
                        best = None                               # centred / backward / forward window:
                        for i0, i1 in ((pos - window, pos + 1 + window), (pos - 2 * window, pos + 1),
                                       (pos, pos + 1 + 2 * window)):
                            pts = win(i0, i1)
                            if len(pts) < 3:
                                continue
                            d, rms, _ = _pca(pts)
                            if best is None or rms < best[1] - 1e-9 * ln.max():
                                best = (d, rms)                   # the straightest window wins (corners)
                        t[fi] = best[0] if best is not None else eo[pos]
            w = np.abs((e * t).sum(1))
            flen, eff = float(ln.sum()), float((ln * w).sum())
            ratio = flen / eff if eff > 0 else np.inf
            fin = np.isfinite(h)
            res = dict(layer=k, nfaces=len(idx), face_length=flen, effective_length=eff, ratio=ratio,
                       n_nan=int((~fin).sum()), n_missing=0, hydchr_fault=np.nan, closed=closed, branched=branched,
                       ends=[] if (closed or verts is None) else [verts[0], verts[-1]])
            hf = h[fin]
            if (~fin).any():
                res["pattern"] = "nan"
            elif (hf < 0).any():
                res["pattern"] = "multiplier"
            elif (hf == 0).all():
                res["pattern"] = "impermeable"
            elif hf.min() > 0 and hf.max() / hf.min() <= 1 + tol_uniform:
                res["pattern"], res["hydchr_fault"] = "uniform", float(hf.mean())
            else:
                def fits(H):
                    rel = np.where(w >= 0.2, np.abs(h / (H * np.maximum(w, 1e-12)) - 1), np.abs(h - H * w) / H * 10)
                    return rel <= 0.1
                ok = w >= 0.3
                H1 = float(np.median(h[ok] / w[ok])) if ok.any() else float(h.max())
                f1 = fits(H1)
                # one family of faces (x- or y-faces on DIS) left at the fault value while the other is weighted
                H2 = float(h.max())
                f2 = fits(H2)
                fam = np.abs(e[:, 0]) >= np.abs(e[:, 1])                  # face along x (a y-face on DIS)
                missing = np.zeros(len(h), bool)
                for cls in (fam, ~fam):
                    oth = ~cls
                    if cls.sum() >= 3 and oth.sum() >= 3:
                        unw = np.abs(h[cls] / H2 - 1) <= 0.02
                        if unw.mean() >= 0.8 and np.median(w[cls]) <= 0.9 and f2[oth].mean() >= 0.8:
                            missing |= cls & (np.abs(h / H2 - 1) <= 0.02) & ~f2
                if missing.any():
                    res["pattern"], res["hydchr_fault"], res["n_missing"] = "missing", H2, int(missing.sum())
                elif f1.mean() >= 0.8:
                    res["pattern"], res["hydchr_fault"] = "weighted", H1
                else:
                    res["pattern"], res["hydchr_fault"] = "other", H1
            out.append(res)
    return out


def staircase_factor(grb, pairs):
    """SUPERSEDED by barriers_along_line (per-face weights, details.md P5); kept so old scripts still run.
    End-to-end distance / summed face length of the (single, open) layer-0 barrier chain made by `pairs`
    [(cellid1, cellid2, ...)]: 1 for a straight wall, 0.707 for a 45 deg DIS staircase. One uniform factor
    is right only for a straight trace (within 0.35 %); it uses the CHORD, so a curved or bent trace is made
    too tight (quarter circle -10 %, S-curve -16 %, grid-following L -29 %), and it is NaN for a closed
    outline, several chains (two faults, a hole) or pairs without layer 0."""
    g = grb if isinstance(grb, Grid) else Grid(grb)
    bars = [dict(node1=g.node(p[0]), node2=g.node(p[1])) for p in pairs if p[0][0] == 0]
    ch = [c for c in barrier_chains(g, bars) if np.isfinite(c["straight"])]
    if len(ch) != 1:
        return np.nan
    return float(ch[0]["straight"] / ch[0]["face_length"])


def hydchr_of(k_wall, b_wall, k_units="m/d"):
    """Hydraulic characteristic K_wall / b_wall in 1/d. PITFALL: hydchr is not K (details.md P2, P3)."""
    f = {"m/d": 1.0, "m/s": 86400.0, "cm/s": 864.0, "ft/d": 0.3048}[k_units]
    return k_wall * f / b_wall


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("ws")
    ap.add_argument("--model")
    ap.add_argument("--time", type=float)
    a = ap.parse_args()
    for b in hfb_flows(a.ws, a.time, a.model):
        print(f"{b['cellid1']} -> {b['cellid2']} hydchr={b['hydchr']:.4g} q={b['q']:.6g} dh={b['dh']:.5g} "
              f"hydchr_eff={b['hydchr_eff']:.5g} adjacent={b['adjacent']} active={b['active']}")


if __name__ == "__main__":
    main()
