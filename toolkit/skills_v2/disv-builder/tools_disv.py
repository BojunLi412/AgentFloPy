"""Read MODFLOW 6 output at (x, y) on DISV (and DIS) grids. Tested on MF6 6.8.1 / flopy 3.11.0.

skills_v2/tools/mf6_read.py now handles DISV too (value_at, series_at, time_to_reach,
drawdown_at, icell, cellid): use it in model scripts. Its DISV interpolation was merged from
interp() here, and tools/test_mf6_read.py checks that both agree. This module is kept because
scripts/check_disv.py and scripts/selftest.py import it.

Coordinates: x, y in the model's coordinates (as in CELL2D / VERTICES; y up).
Interpolation: piecewise-linear on the Delaunay triangulation of the wet cell centres of
the layer (exact at cell centres); outside the hull of centres, linear extrapolation from the nearest triangle.

Usage from a script:
    import sys; sys.path.insert(0, "<repo>/skills_v2/disv-builder"); from tools_disv import *
    h  = value_at("ws/gwf.hds", "ws/gwf.disv.grb", x=250, y=150)            # last saved time
    c  = value_at("ws/gwt.ucn", "ws/gwf.disv.grb", 250, 150, text="CONCENTRATION", time=365.0)
    t, v = series_at("ws/gwt.ucn", "ws/gwf.disv.grb", 250, 150, text="CONCENTRATION")
    t50 = time_to_reach("ws/gwt.ucn", "ws/gwf.disv.grb", 50, 0.5, 50.0)
    s  = drawdown_at("ws/gwf.hds", "ws/gwf.disv.grb", 630, 400, t0=(0, 0), t1=(59, 1))
    n  = icell("ws/gwf.disv.grb", 250, 150, layer=1)          # 1-based node (PRT icell, .lst messages)
    k, ic = cellid("ws/gwf.disv.grb", 250, 150, z=5.0)        # 0-based (layer, icell2d) for packages
    h2 = layer_array(HeadFile(...).get_data())                # (nlay, 1, ncpl) -> (nlay, ncpl)
Command line:
    python tools_disv.py FILE GRB X Y [--text CONCENTRATION] [--time T] [--layer 0]
"""
from __future__ import annotations

import argparse
from functools import lru_cache

import flopy
import numpy as np
from scipy.spatial import Delaunay

DRY = 1e29


def _cross(a, b):
    """z of the 2D cross product (numpy 2.x np.cross rejects 2-vectors)."""
    a, b = np.asarray(a), np.asarray(b)
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


@lru_cache(maxsize=8)
def grid(grb):
    """flopy modelgrid (VertexGrid for DISV, StructuredGrid for DIS) from a .grb file."""
    return flopy.mf6.utils.MfGrdFile(str(grb)).modelgrid


def centres(mg):
    """Flat cell-centre arrays (ncpl,) for DIS or DISV."""
    return np.ravel(mg.xcellcenters), np.ravel(mg.ycellcenters)


def ncpl_of(mg):
    return int(np.prod(np.shape(mg.xcellcenters)))


def layer_array(a, mg=None):
    """Any head/conc array ((nlay,1,ncpl) DISV, (nlay,nrow,ncol) DIS) -> (nlay, ncpl)."""
    a = np.asarray(a)
    return a.reshape(a.shape[0], -1)


def cellid(grb, x, y, z=None, layer=0):
    """0-based cellid for package input: (layer, icell2d) on DISV, (layer, row, col) on DIS.
    With z, the layer comes from the grid (z is an elevation)."""
    mg = grid(grb)
    if z is not None:
        out = mg.intersect(x, y, z)
        return tuple(int(v) for v in out)            # (lay, icell2d) or (lay, row, col)
    ic = mg.intersect(x, y)
    return (layer, *[int(v) for v in np.atleast_1d(ic)])


def icell(grb, x, y, layer=0):
    """1-based node number (PRT icell, MF6 messages) of the cell containing (x, y)."""
    mg = grid(grb)
    ic = mg.intersect(x, y)
    if isinstance(ic, tuple):                         # DIS: (row, col)
        ic = ic[0] * mg.ncol + ic[1]
    return int(layer * ncpl_of(mg) + int(ic) + 1)


def interp(a1d, mg, x, y):
    """Value at (x, y) from one layer's (ncpl,) array (dry/inactive cells ignored)."""
    a1d = np.asarray(a1d, float).ravel()
    xc, yc = centres(mg)
    wet = np.abs(a1d) < DRY
    x0, x1, y0, y1 = mg.extent
    tol = 1e-6 * max(x1 - x0, y1 - y0)
    if not (x0 - tol <= x <= x1 + tol and y0 - tol <= y <= y1 + tol):
        raise ValueError(f"({x}, {y}) is outside the grid extent {mg.extent}")
    pts = np.c_[xc[wet], yc[wet]]
    if len(pts) < 3 or np.ptp(pts[:, 0]) == 0 or np.ptp(pts[:, 1]) == 0:
        # 1D row/column: interpolate along the varying axis
        axis = 0 if np.ptp(pts[:, 0]) > 0 else 1
        s = pts[:, axis]
        o = np.argsort(s)
        return float(np.interp((x, y)[axis], s[o], a1d[wet][o]))
    tri = _delaunay(pts.tobytes(), pts.shape)
    simp = int(tri.find_simplex([[x, y]])[0])
    if simp < 0:
        # outside the hull of wet centres (e.g. between the outer centres and the grid edge):
        # extrapolate linearly from the nearest triangle (exact for a linear field)
        cen = pts[tri.simplices].mean(axis=1)
        simp = int(np.argmin(np.hypot(cen[:, 0] - x, cen[:, 1] - y)))
    b = tri.transform[simp, :2] @ (np.array([x, y]) - tri.transform[simp, 2])
    w = np.r_[b, 1 - b.sum()]
    return float(w @ a1d[wet][tri.simplices[simp]])


@lru_cache(maxsize=16)
def _delaunay(buf, shape):
    return Delaunay(np.frombuffer(buf).reshape(shape))


def _file(path, text):
    return flopy.utils.HeadFile(str(path)) if text == "HEAD" else flopy.utils.HeadFile(str(path), text=text)


def value_at(path, grb, x, y, text="HEAD", time=None, kstpkper=None, layer=0):
    """Value at (x, y) at `time` (nearest saved time) or `kstpkper`; default = last record."""
    f = _file(path, text)
    if kstpkper is not None:
        a = f.get_data(kstpkper=kstpkper)
    elif time is not None:
        times = np.array(f.get_times())
        a = f.get_data(totim=float(times[np.argmin(np.abs(times - time))]))
    else:
        a = f.get_data()
    return interp(layer_array(a)[layer], grid(grb), x, y)


def series_at(path, grb, x, y, text="HEAD", layer=0):
    f = _file(path, text)
    mg = grid(grb)
    times = np.array(f.get_times())
    return times, np.array([interp(layer_array(f.get_data(totim=t))[layer], mg, x, y) for t in times])


def time_to_reach(path, grb, x, y, value, text="CONCENTRATION", layer=0):
    t, v = series_at(path, grb, x, y, text, layer)
    s = np.sign(v - value)
    idx = np.where(s[1:] != s[:-1])[0]
    if len(idx) == 0:
        raise ValueError(f"value {value} not reached; series range {v.min():.4g}-{v.max():.4g}")
    k = idx[0]
    return float(t[k] + (value - v[k]) * (t[k + 1] - t[k]) / (v[k + 1] - v[k]))


def drawdown_at(hds, grb, x, y, t0, t1, layer=0):
    return value_at(hds, grb, x, y, kstpkper=t0, layer=layer) - value_at(hds, grb, x, y, kstpkper=t1, layer=layer)


# ------------------------------------------------------------------ geometry
def cell_polygons(mg):
    """List of (nv, 2) vertex arrays, one per icell2d, in file order (DISV only)."""
    verts = np.asarray(mg.verts)
    return [verts[np.asarray(iv, int)] for iv in mg.iverts]


def signed_areas(mg):
    """Shoelace signed area per cell: NEGATIVE = clockwise (what MF6 wants)."""
    out = []
    for p in cell_polygons(mg):
        if len(p) > 1 and np.allclose(p[0], p[-1]):
            p = p[:-1]
        x, y = p[:, 0], p[:, 1]
        out.append(0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y)))
    return np.array(out)


def hanging_vertices(mg, tol=1e-6):
    """(icell2d, ivert) pairs where a vertex lies strictly inside an edge of a cell that does
    not list it. Each pair is a missing connection (an internal no-flow barrier)."""
    verts = np.asarray(mg.verts, float)
    bad = []
    for ic, iv in enumerate(mg.iverts):
        iv = [int(v) for v in iv]
        if len(iv) > 1 and iv[0] == iv[-1]:
            iv = iv[:-1]
        own = set(iv)
        lo, hi = verts[iv].min(0) - tol, verts[iv].max(0) + tol
        cand = np.where(np.all((verts >= lo) & (verts <= hi), axis=1))[0]
        cand = [c for c in cand if c not in own]
        if not cand:
            continue
        P = verts[cand]
        for a, b in zip(iv, iv[1:] + iv[:1]):
            A, B = verts[a], verts[b]
            AB = B - A
            L2 = float(AB @ AB)
            if L2 == 0:
                continue
            t = ((P - A) @ AB) / L2
            d = np.abs(_cross(AB, P - A)) / np.sqrt(L2)
            hit = (t > 1e-9) & (t < 1 - 1e-9) & (d < tol * max(1.0, np.sqrt(L2)))
            bad += [(ic, int(cand[k])) for k in np.where(hit)[0]]
    return bad


def non_orthogonality(mg):
    """Max angle (deg) between the centre-to-centre line and the shared-face normal, and the
    max offset of the centre line's crossing point from the face midpoint / face length."""
    verts = np.asarray(mg.verts, float)
    xc, yc = centres(mg)
    edges = {}
    for ic, iv in enumerate(mg.iverts):
        iv = [int(v) for v in iv]
        if len(iv) > 1 and iv[0] == iv[-1]:
            iv = iv[:-1]
        for a, b in zip(iv, iv[1:] + iv[:1]):
            edges.setdefault((min(a, b), max(a, b)), []).append(ic)
    worst_ang, worst_off = 0.0, 0.0
    for (a, b), cells in edges.items():
        if len(cells) != 2:
            continue
        n, m = cells
        A, B = verts[a], verts[b]
        f = B - A
        c = np.array([xc[m] - xc[n], yc[m] - yc[n]])
        ang = np.degrees(np.arcsin(min(1.0, abs(f @ c) / (np.linalg.norm(f) * np.linalg.norm(c) + 1e-30))))
        worst_ang = max(worst_ang, ang)
        # where does the centre line cross the face line?
        den = _cross(f, c)
        if abs(den) > 1e-12:
            s = _cross(np.array([xc[n], yc[n]]) - A, c) / den        # position along the face (0..1)
            worst_off = max(worst_off, abs(s - 0.5))
    return worst_ang, worst_off


def axis_aligned(mg, tol=1e-9):
    """True if every cell edge is horizontal or vertical (structured / quadtree grids)."""
    verts = np.asarray(mg.verts, float)
    for iv in mg.iverts:
        p = verts[[int(v) for v in iv]]
        d = np.roll(p, -1, axis=0) - p
        if np.any((np.abs(d[:, 0]) > tol) & (np.abs(d[:, 1]) > tol)):
            return False
    return True


def centres_inside(mg):
    """Boolean per cell: is (xc, yc) inside its polygon (convex test, clockwise order)."""
    xc, yc = centres(mg)
    out = []
    for ic, p in enumerate(cell_polygons(mg)):
        if len(p) > 1 and np.allclose(p[0], p[-1]):
            p = p[:-1]
        e = np.roll(p, -1, axis=0) - p
        w = np.array([xc[ic], yc[ic]]) - p
        cr = e[:, 0] * w[:, 1] - e[:, 1] * w[:, 0]
        out.append(bool(np.all(cr <= 1e-6 * np.abs(e).max() ** 2) or np.all(cr >= -1e-6 * np.abs(e).max() ** 2)))
    return np.array(out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("file"); ap.add_argument("grb"); ap.add_argument("x", type=float); ap.add_argument("y", type=float)
    ap.add_argument("--text", default="HEAD"); ap.add_argument("--time", type=float); ap.add_argument("--layer", type=int, default=0)
    a = ap.parse_args()
    print(value_at(a.file, a.grb, a.x, a.y, a.text, a.time, layer=a.layer))
