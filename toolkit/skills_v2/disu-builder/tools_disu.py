"""Read MODFLOW 6 output at (x, y[, z]) on DISU grids, and DISU geometry helpers.
Tested on MF6 6.8.1 / flopy 3.11.0 (skills_v2/disu-builder/scripts/selftest.py runs test()).

The readers now live in skills_v2/tools/mf6_read.py, which routes value_at / series_at / drawdown_at /
icell / cellid to its DISU branch when the grb is DISU (options z=, nodes=, layer= + nodelay=). This
module keeps its names as thin wrappers (same behaviour) plus the geometry helpers check_disu.py uses
(signed_area, shared_edge, point_in_poly, grid). Before the merge mf6_read raised on DISU and its
cellid(grb, x, y, layer=k) SILENTLY returned (k, node), which flopy writes as node k+1 (SKILL.md P10,
P11); mf6_read.cellid now returns (node,) or raises ValueError.

DISU has no layers. A "layer" is chosen by one of (in this order):
    nodes=array     explicit 0-based node numbers (e.g. the builder's node map for layer k)
    z=elevation     every node whose BOT <= z <= TOP (a horizontal slice; works across pinch-outs)
    layer=k + nodelay=[n0, n1, ...]   node counts per layer (Gridgen get_nodelay(), get_disu_kwargs)
    nothing         all nodes, allowed only when no two nodes overlap vertically (one layer)
Interpolation: piecewise-linear on the Delaunay triangulation of the wet centres of the selected
nodes (exact at centres), linear extrapolation from the nearest triangle outside their hull.
Numbering: node / cellid are 0-based (flopy input: cellid = (node,)); icell is 1-based (MF6 files).
Heads on DISU are (1, 1, nodes) in the file; heads() returns (nodes,).
Point location needs VERTICES/CELL2D in the DISU input (the grb has them only then; P12).

Usage:
    import sys; sys.path.insert(0, "<repo>/skills_v2/tools"); import mf6_read as R     # preferred
    h  = R.value_at("ws/gwf.hds", "ws/gwf.disu.grb", 250, 150, z=5.0)
    cid = R.cellid("ws/gwf.disu.grb", 250, 150, z=5.0)       # (node,)
    import sys; sys.path.insert(0, "<repo>/skills_v2/disu-builder"); import tools_disu as TU
    h  = TU.value_at("ws/gwf.hds", "ws/gwf.disu.grb", 250, 150, z=5.0)
    t, v = TU.series_at("ws/gwt.ucn", "ws/gwf.disu.grb", 250, 150, text="CONCENTRATION", z=5.0)
    n  = TU.node_at("ws/gwf.disu.grb", 250, 150, z=5.0)      # 0-based node -> package cellid (n,)
    cid = TU.cellid("ws/gwf.disu.grb", 250, 150, z=5.0)       # (node,)
    ic = TU.icell("ws/gwf.disu.grb", 250, 150, z=5.0)         # 1-based node (MF6 messages, obs ids)
Command line:
    python tools_disu.py FILE GRB X Y [--z Z] [--text CONCENTRATION] [--time T]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import flopy
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import mf6_read as R  # noqa: E402

DRY = R.DRY
Grid = R.DisuGrid                 # DISU geometry from a .disu.grb (nodes, ia/ja, top, bot, idomain, xc, yc, polys)
grid = R.disu_grid                # cached Grid of a grb path
point_in_poly = R.point_in_poly
layer_nodes = R.disu_layer_nodes  # (grb, z=None, layer=None, nodelay=None, nodes=None) -> 0-based nodes
interp = R._interp_disu           # (a, grb, x, y, sel) -> value from the (nodes,) array a on the nodes sel


# ------------------------------------------------------------------ geometry
def signed_area(p):
    """Shoelace area; NEGATIVE = clockwise (y up)."""
    p = np.asarray(p, float)
    if len(p) > 1 and np.allclose(p[0], p[-1]):
        p = p[:-1]
    x, y = p[:, 0], p[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


def shared_edge(pn, pm, tol=1e-6):
    """Overlap of the edges of polygons pn and pm. Returns (length, normal, mid) where normal is the
    unit normal of the shared edge (orientation not fixed) and mid a point on it; length 0 if none.
    Works with hanging vertices missing (a coarse edge overlapping part of a fine edge)."""
    def edges(p):
        p = np.asarray(p, float)
        if len(p) > 1 and np.allclose(p[0], p[-1]):
            p = p[:-1]
        return [(p[i], p[(i + 1) % len(p)]) for i in range(len(p))]
    total, normal, mid = 0.0, None, None
    scale = max(np.ptp(np.asarray(pn, float), axis=0).max(), np.ptp(np.asarray(pm, float), axis=0).max(), 1.0)
    for A, B in edges(pn):
        d = B - A
        L = float(np.hypot(*d))
        if L == 0:
            continue
        u = d / L
        nrm = np.array([-u[1], u[0]])
        for C, D in edges(pm):
            if abs((C - A) @ nrm) > tol * scale or abs((D - A) @ nrm) > tol * scale:
                continue                     # not on the same line
            s0, s1 = sorted([(C - A) @ u, (D - A) @ u])
            lo, hi = max(0.0, s0), min(L, s1)
            if hi - lo > tol * scale:
                total += hi - lo
                normal = nrm
                mid = A + u * 0.5 * (lo + hi)
    return total, normal, mid


# ------------------------------------------------------------------ node selection and values (mf6_read)
def node_at(grb, x, y, z=None):
    """0-based node containing (x, y) (and z if given). A point on a shared edge goes to the lowest
    node number. Without z on a multi-layer grid: the top-most node containing (x, y)."""
    return R.disu_node_at(grb, x, y, z=z)


def cellid(grb, x, y, z=None):
    """0-based DISU cellid for package input: a 1-tuple (node,)."""
    return (node_at(grb, x, y, z),)


def icell(grb, x, y, z=None):
    """1-based node number (MF6 messages, OBS ids, cbc 'node' fields)."""
    return node_at(grb, x, y, z) + 1


def heads(path, text="HEAD", **kw):
    """(nodes,) array of one record of a DISU head/concentration file (kwargs: totim/kstpkper)."""
    f = flopy.utils.HeadFile(str(path)) if text == "HEAD" else flopy.utils.HeadFile(str(path), text=text)
    return np.asarray(f.get_data(**kw)).ravel()


def _need_disu(grb):
    if R._grb_type(grb) != "DISU":
        raise ValueError(f"{grb} is not a DISU grid; use skills_v2/tools/mf6_read.py")


def value_at(path, grb, x, y, text="HEAD", time=None, kstpkper=None, z=None, layer=None, nodelay=None, nodes=None):
    """Value at (x, y) in the node set chosen by z / layer+nodelay / nodes (last record by default)."""
    _need_disu(grb)
    return R.value_at(path, grb, x, y, text=text, time=time, kstpkper=kstpkper, layer=layer, z=z,
                      nodelay=nodelay, nodes=nodes)


def series_at(path, grb, x, y, text="HEAD", z=None, layer=None, nodelay=None, nodes=None):
    _need_disu(grb)
    return R.series_at(path, grb, x, y, text=text, layer=layer, z=z, nodelay=nodelay, nodes=nodes)


def drawdown_at(hds, grb, x, y, t0, t1, z=None, layer=None, nodelay=None, nodes=None):
    """h(t0) - h(t1) at (x, y); t0, t1 are kstpkper tuples (+ = the head fell)."""
    _need_disu(grb)
    return R.drawdown_at(hds, grb, x, y, t0, t1, layer=layer, z=z, nodelay=nodelay, nodes=nodes)


# ------------------------------------------------------------------ self-test (run by scripts/selftest.py)
def test(ws_disu, ws_dis, nrow, ncol, nlay, points):
    """Compare with the DIS twin written by the template's dis2disu mode. Returns list of (name, ok, info)."""
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
    import mf6_read as R
    out = []
    ug, sg = f"{ws_disu}/gwf.disu.grb", f"{ws_dis}/gwf.dis.grb"
    uh, sh_ = f"{ws_disu}/gwf.hds", f"{ws_dis}/gwf.hds"
    ncpl = nrow * ncol
    zmid = None
    for x, y, k in points:
        hs = R.value_at(sh_, sg, x, y, layer=k)
        nodes = np.arange(k * ncpl, (k + 1) * ncpl)
        hu_nodes = value_at(uh, ug, x, y, nodes=nodes)
        hu_lay = value_at(uh, ug, x, y, layer=k, nodelay=[ncpl] * nlay)
        g = grid(ug)
        zmid = 0.5 * (g.top[nodes[0]] + g.bot[nodes[0]])
        hu_z = value_at(uh, ug, x, y, z=zmid)
        r, c = R.cellid(sg, x, y, layer=k)[1:]
        n_expect = k * ncpl + r * ncol + c
        n_got = node_at(ug, x, y, z=zmid)
        ok = max(abs(hs - hu_nodes), abs(hs - hu_lay), abs(hs - hu_z)) < 1e-9 and n_got == n_expect \
            and icell(ug, x, y, z=zmid) == R.icell(sg, x, y, layer=k) and cellid(ug, x, y, z=zmid) == (n_expect,)
        out.append((f"tools_disu ({x}, {y}, layer {k})", ok,
                    f"h DIS {hs:.6f} / DISU nodes {hu_nodes:.6f} layer {hu_lay:.6f} z {hu_z:.6f}; node {n_got} (expect {n_expect})"))
    # mf6_read on DISU (P11, fixed by the merge): routes to the DISU branch; cellid(layer=k) no longer
    # returns the silent 2-tuple (k, node): it needs nodelay= or z=, else ValueError
    x, y, k = points[0]
    nodes = np.arange(k * ncpl, (k + 1) * ncpl)
    g = grid(ug)
    zk = 0.5 * (g.top[nodes[0]] + g.bot[nodes[0]])
    r, c = R.cellid(sg, x, y, layer=k)[1:]
    n_expect = k * ncpl + r * ncol + c
    try:
        R.cellid(ug, x, y, layer=k)
        err = "no error"
    except ValueError:
        err = "ValueError"
    got_l = R.cellid(ug, x, y, layer=k, nodelay=[ncpl] * nlay)
    got_z = R.cellid(ug, x, y, z=zk)
    hv = R.value_at(uh, ug, x, y, z=zk)
    ok = (err == "ValueError" and got_l == got_z == (n_expect,) and R.icell(ug, x, y, z=zk) == n_expect + 1
          and abs(hv - value_at(uh, ug, x, y, nodes=nodes)) < 1e-12)
    out.append(("mf6_read on DISU (P11 fixed)", ok,
                f"cellid(layer={k}) -> {err}; cellid(layer={k}, nodelay) = {got_l}, cellid(z={zk:g}) = {got_z} "
                f"(expect ({n_expect},)); value_at(z=) {hv:.6f}"))
    # series / drawdown
    t, v = series_at(uh, ug, x, y, z=zmid)
    dd = drawdown_at(uh, ug, x, y, (0, 0), (0, 0), z=zmid)
    out.append(("tools_disu series_at / drawdown_at", len(t) >= 1 and abs(dd) < 1e-12, f"{len(t)} records, dd(t0=t1) = {dd}"))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("file"); ap.add_argument("grb"); ap.add_argument("x", type=float); ap.add_argument("y", type=float)
    ap.add_argument("--z", type=float); ap.add_argument("--text", default="HEAD"); ap.add_argument("--time", type=float)
    a = ap.parse_args()
    print(value_at(a.file, a.grb, a.x, a.y, text=a.text, time=a.time, z=a.z))
