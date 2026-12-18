"""Verified GWF-on-DISU template (MF6 6.8.1, flopy 3.11.0). Copy and edit; do not import.

Units: meters and DAYS throughout (K in m/d, Q in m3/d, recharge in m/d).
DISU = a list of nodes, each with its own TOP, BOT and AREA, plus an explicit connection list
(IAC/JA with IHC, CL12, HWVA, ANGLDEGX). There are no layers, rows or cell2d-per-layer: a cellid is
the 1-tuple (node,), 0-based in flopy. Heads come back as (1, 1, nodes).

Grid routes (flopy's standard tools; the env has gridgen, shapely, pyshp, geopandas):
  flopy.utils.gridutil.get_disu_kwargs      a DIS grid as DISU (return_vertices=True for plotting)
  flopy.utils.gridgen.Gridgen               quadtree refinement that may differ by layer:
      add_refinement_features(..., layers) -> build -> get_gridprops_disu6() + get_gridprops_gnc6(dis_type="disu")
  flopy.utils.cvfdutil.gridlist_to_verts    nested parent/child grids -> disv_to_disu() below
  flopy.utils.gnc.get_gnc                   ghost nodes for any quadtree-like UnstructuredGrid
  disv_to_disu() below                      any (vertices, cell2d) layout + top/botm -> DISU, with
                                            pinched-out cells removed and connected through
Binaries: find_exe() (PATH, then the python env's bin); always pass exe_name explicitly.

Modes (see SKILL.md decision table):
  "dis2disu"  3-layer 15x21 DIS written as DISU (get_disu_kwargs) in WS and as DIS in WS/ref -> identical heads
  "quadtree"  Gridgen quadtree (80 -> 10 m) around a pumping well, 1 layer, GNC from Gridgen -> Thiem
              (--gnc implicit|explicit|none, --xt3d; --grid nested: cvfdutil parent/child ratio 3 + flopy get_gnc)
  "layered"   Gridgen, 2 layers, well layer refined to 10 m, upper layer to 20 m (--top-level 0: upper
              layer left at 80 m), GNC -> fine DIS twin in WS/ref
  "pinchout"  3 layers 15x21, the middle aquitard pinched out in a window: DISU without those cells and
              layer 1 connected straight to layer 3 -> DIS with IDOMAIN -1 in WS/ref (identical heads)

Run:  python disu_template.py --mode quadtree --ws /path/to/ws --exe /path/to/mf6
Check: python skills_v2/tools/check_all.py WS  (runs scripts/check_disu.py; options in SKILL.md section 3)
"""

from __future__ import annotations

import argparse
import os
import shutil
from pathlib import Path

import flopy
import numpy as np

SIM, GWF = "sim", "gwf"

# ---------------------------------------------------------------- inputs (m, d)
# dis2disu / pinchout: 3 layers, 15 x 21 cells of 50 m; CHD left/right, RCH on top, well in layer 3
S_NLAY, S_NROW, S_NCOL, S_D = 3, 15, 21, 50.0
S_TOP, S_BOTM = 30.0, [20.0, 15.0, 0.0]
S_K, S_K33 = [10.0, 0.05, 20.0], [1.0, 0.005, 2.0]     # aquifer / aquitard / aquifer
S_HL, S_HR, S_RCH, S_Q = 40.0, 35.0, 5e-4, -300.0
S_WELL = (2, 7, 12)                                    # (layer, row, col) of the DIS twin
S_WINDOW = (slice(5, 10), slice(8, 13))                 # pinchout: rows 5-9, cols 8-12 of layer 2

# quadtree / layered: 2000 m square, 25 x 80 m base cells, well at the centre of a 10 m cell
K = 10.0
Q_WELL = -500.0
H0 = 20.0
Q_L, Q_N0 = 2000.0, 25
Q_LEVELS = [(400.0, 1), (160.0, 2), (60.0, 3)]          # (half-width of the square around the well, level)
Q_WELL_XY = (1005.0, 1005.0)
Q_TOP, Q_BOT = 10.0, 0.0                               # quadtree: 1 layer, T = K * 10 = 100 m2/d
L_TOP, L_BOTM, L_K33 = 20.0, [10.0, 0.0], 0.5           # layered: 2 layers, well in layer 2
N_CHILD = (9, 16, 3)                                    # nested: parent rows/cols 9..15 refined x3
N_WELL_XY = (1000.0, 1000.0)                            # centre of the middle child cell


# ------------------------------------------------------------------ helpers
def find_exe(name):
    """Path of a grid-generator binary (gridgen). PATH without the folder `import flopy` appends
    (its stale binaries would be used silently), then the python env's bin. Pass it as exe_name."""
    import sys
    import flopy.mbase
    skip = Path(flopy.mbase.flopy_bin).resolve()
    path = os.pathsep.join(p for p in os.environ.get("PATH", "").split(os.pathsep)
                           if p and Path(p).resolve() != skip)
    exe = shutil.which(name, path=path)
    if exe is None:
        cand = Path(sys.executable).parent / name
        exe = str(cand) if cand.exists() else None
    if exe is None:
        raise SystemExit(f"{name} binary not found on PATH or next to {sys.executable}")
    return exe


def _poly(cell2d_row, xy):
    return xy[[int(v) for v in cell2d_row[4:4 + int(cell2d_row[3])]]]


def node_of_point(kw, x, y, z=None):
    """0-based DISU node containing (x, y[, z]) from the DISU kwargs (vertices + cell2d).
    PITFALL: the DISU cellid is the 1-tuple (node,). A 2-tuple (k, icell) is NOT rejected: flopy
    writes its FIRST number as the node (well moved to node k+1: max |dh| 1.95 m, SKILL.md P10)."""
    from matplotlib.path import Path as MPath
    xy = np.array([[v[1], v[2]] for v in kw["vertices"]], float)
    top, bot = np.asarray(kw["top"], float), np.asarray(kw["bot"], float)
    for row in kw["cell2d"]:
        n = int(row[0])
        if z is not None and not (bot[n] <= z <= top[n]):
            continue
        if MPath(_poly(row, xy)).contains_point((x, y), radius=1e-9) or \
                MPath(_poly(row, xy)).contains_point((x, y), radius=-1e-9):
            return n
    raise ValueError(f"({x}, {y}, {z}) is not inside any node")


def perimeter_nodes(kw, L, z=None):
    """Nodes with an edge (two vertices) on the square [0, L]^2 boundary (optionally only those spanning z)."""
    xy = np.array([[v[1], v[2]] for v in kw["vertices"]], float)
    top, bot = np.asarray(kw["top"], float), np.asarray(kw["bot"], float)
    out = []
    for row in kw["cell2d"]:
        n = int(row[0])
        if z is not None and not (bot[n] <= z <= top[n]):
            continue
        p = _poly(row, xy)
        for c, v in ((0, 0.0), (0, L), (1, 0.0), (1, L)):
            if np.sum(np.abs(p[:, c] - v) < 1e-6) >= 2:
                out.append(n)
                break
    return out


# ---- route 1: a DIS grid written as DISU (flopy get_disu_kwargs) -------------------------------------
def dis_as_disu():
    """PITFALL: pass return_vertices=True. Without VERTICES/CELL2D MF6 runs, but the grb has no
    polygons: MfGrdFile(...).modelgrid is None, so no plot, no intersect, no mf6_read/tools_disu
    lookup (SKILL.md P12). With it you also get ANGLDEGX, which XT3D, specific discharge and GWT
    dispersion need (MF6 stops without it, P13)."""
    from flopy.utils.gridutil import get_disu_kwargs
    kw = get_disu_kwargs(S_NLAY, S_NROW, S_NCOL, S_D, S_D, S_TOP, np.array(S_BOTM), return_vertices=True)
    node = np.arange(S_NLAY * S_NROW * S_NCOL).reshape(S_NLAY, S_NROW, S_NCOL)
    return kw, node


# ---- route 2: any DISV layout (+ layers, + pinch-outs) -> DISU ------------------------------------------
def disv_to_disu(vertices, cell2d, top, botm, active=None, connect_through=True):
    """(vertices, cell2d) in DISV form (clockwise, 0-based), top (ncpl,), botm (nlay, ncpl) -> DISU kwargs.
    active (nlay, ncpl) bool: False removes a cell (e.g. a pinched-out layer, thickness 0).
    Returns (kwargs, node) where node[k, icell2d] is the 0-based DISU node or -1.

    Connections, per node, own node FIRST and the others in ASCENDING order:
      horizontal (IHC=1): cells whose edges overlap (hanging vertices not required); HWVA = shared
        edge length; CL12 = distance from the node centre to the shared edge (NOT half the centre
        distance: on a coarse-fine face they differ); ANGLDEGX = angle of the outward normal
        (0 = +x/east, 90 = +y/north, 180 = west, 270 = south).
      vertical (IHC=0): to the next active cell below at the same icell2d (and above); HWVA = the
        horizontal AREA, CL12 = half the thickness (MF6 ignores vertical CL12 and uses TOP/BOT).
    PITFALL: removing a pinched-out cell without the through connection leaves the layers above and
    below UNCONNECTED there; MF6 runs normally: max |dh| 0.464 m (SKILL.md P2). DISU has no IDOMAIN
    -1 pass-through (MF6 stops, P16): connect_through=True does it here.
    PITFALL: MF6 6.8.1 stops if JA is not sorted after the diagonal (P15)."""
    xy = np.array([[v[1], v[2]] for v in vertices], float)
    ncpl = len(cell2d)
    botm = np.atleast_2d(np.asarray(botm, float))
    nlay = botm.shape[0]
    top = np.broadcast_to(np.asarray(top, float), (ncpl,))
    tops = np.vstack([top, botm[:-1]])
    act = np.ones((nlay, ncpl), bool) if active is None else np.asarray(active, bool)
    node = -np.ones((nlay, ncpl), int)
    node[act] = np.arange(int(act.sum()))
    polys = [_poly(r, xy) for r in cell2d]
    xc = np.array([r[1] for r in cell2d], float)
    yc = np.array([r[2] for r in cell2d], float)
    area = np.array([abs(0.5 * (np.dot(p[:, 0], np.roll(p[:, 1], -1)) - np.dot(np.roll(p[:, 0], -1), p[:, 1])))
                     for p in (q[:-1] if np.allclose(q[0], q[-1]) else q for q in polys)])
    # horizontal neighbours in 2D: group edges by their supporting line, then overlap along it
    lines = {}
    for ic, p in enumerate(polys):
        if np.allclose(p[0], p[-1]):
            p = p[:-1]
        for a, b in zip(p, np.roll(p, -1, axis=0)):
            d = b - a
            L = float(np.hypot(*d))
            if L == 0:
                continue
            u = d / L
            if u[0] < -1e-12 or (abs(u[0]) <= 1e-12 and u[1] < 0):
                u = -u
            nrm = np.array([-u[1], u[0]])
            key = (round(u[0], 6), round(u[1], 6), round(float(a @ nrm), 4))
            s0, s1 = sorted([float(a @ u), float(b @ u)])
            lines.setdefault(key, []).append((ic, s0, s1, u, nrm, float(a @ nrm)))
    nb2d = {}
    for segs in lines.values():
        for i in range(len(segs)):
            for j in range(i + 1, len(segs)):
                ci, a0, a1, u, nrm, off = segs[i]
                cj, b0, b1 = segs[j][0], segs[j][1], segs[j][2]
                if ci == cj:
                    continue
                lo, hi = max(a0, b0), min(a1, b1)
                if hi - lo > 1e-6:
                    mid = u * 0.5 * (lo + hi) + nrm * off
                    for c1, c2 in ((ci, cj), (cj, ci)):
                        w, _ = nb2d.get((c1, c2), (0.0, None))
                        nb2d[(c1, c2)] = (w + hi - lo, (mid, nrm))
    nbrs = {}
    for (c1, c2), (w, (mid, nrm)) in nb2d.items():
        v = mid - np.array([xc[c1], yc[c1]])
        n_out = nrm if v @ nrm > 0 else -nrm
        cl = float(abs(v @ nrm))
        ang = float(np.degrees(np.arctan2(n_out[1], n_out[0])) % 360.0)
        nbrs.setdefault(c1, []).append((c2, w, cl, ang))
    iac, ja, ihc, cl12, hwva, angl, ntop, nbot, narea, c2d = [], [], [], [], [], [], [], [], [], []
    for k in range(nlay):
        for ic in range(ncpl):
            if not act[k, ic]:
                continue
            n = node[k, ic]
            th = tops[k, ic] - botm[k, ic]
            conns = []
            for kk in list(range(k - 1, -1, -1)):            # the next active cell above
                if act[kk, ic]:
                    conns.append((node[kk, ic], 0, 0.5 * th, area[ic], 0.0))
                    break
                if not connect_through:
                    break
            for kk in range(k + 1, nlay):                     # the next active cell below
                if act[kk, ic]:
                    conns.append((node[kk, ic], 0, 0.5 * th, area[ic], 0.0))
                    break
                if not connect_through:
                    break
            for c2, w, cl, ang in nbrs.get(ic, []):
                if act[k, c2]:
                    conns.append((node[k, c2], 1, cl, w, ang))
            conns.sort(key=lambda c: c[0])
            iac.append(1 + len(conns))
            ja += [n] + [c[0] for c in conns]
            ihc += [1] + [c[1] for c in conns]
            cl12 += [0.0] + [c[2] for c in conns]
            hwva += [0.0] + [c[3] for c in conns]
            angl += [0.0] + [c[4] for c in conns]
            ntop.append(tops[k, ic]); nbot.append(botm[k, ic]); narea.append(area[ic])
            r = cell2d[ic]
            c2d.append([int(n), float(r[1]), float(r[2]), int(r[3])] + [int(v) for v in r[4:4 + int(r[3])]])
    kw = dict(nodes=int(act.sum()), nja=len(ja), top=np.array(ntop), bot=np.array(nbot), area=np.array(narea),
              iac=np.array(iac), ja=np.array(ja), ihc=np.array(ihc), cl12=np.array(cl12), hwva=np.array(hwva),
              angldegx=np.array(angl), nvert=len(vertices), vertices=[list(v) for v in vertices], cell2d=c2d)
    return kw, node


def structured_disv(nrow, ncol, d):
    """Row-major 2D layout (row 0 north) as DISV vertices/cell2d: icell2d = i*ncol + j."""
    xy = {}
    verts, c2d = [], []
    for i in range(nrow):
        for j in range(ncol):
            y0 = (nrow - i) * d
            ring = [(j * d, y0), ((j + 1) * d, y0), ((j + 1) * d, y0 - d), (j * d, y0 - d)]    # clockwise
            iv = []
            for p in ring:
                if p not in xy:
                    xy[p] = len(verts)
                    verts.append([len(verts), p[0], p[1]])
                iv.append(xy[p])
            c2d.append([i * ncol + j, (j + 0.5) * d, (nrow - i - 0.5) * d, 4] + iv)
    return verts, c2d


# ---- route 3: Gridgen quadtree (layered refinement allowed) ---------------------------------------------
def gridgen_disu(ws, nlay, top, botm, levels_by_layer, xw, yw):
    """Gridgen quadtree on a Q_N0 x Q_N0 base grid; levels_by_layer[k] = list of (half-width, level)
    squares around (xw, yw) for layer k. Returns (disu kwargs, gnc kwargs, nodelay).

    PITFALL: get_gridprops_gnc6() defaults to dis_type="disv" and returns (layer, node) cellids,
    which flopy's DISU GNC rejects with an IndexError: pass dis_type="disu" (SKILL.md P17).
    PITFALL: Gridgen ghost nodes are HORIZONTAL only. Where the refinement differs between layers,
    the coarse-over-fine vertical connections are not corrected: keep neighbouring layers within
    one level (the well layer at 10 m under an 80 m layer: 0.034 m vs 0.0024 m with 20 m, P5).
    Gridgen cell2d lists the 4 corners only (no hanging vertices): fine for DISU, where the
    connections come from JA, not from shared vertices."""
    from flopy.discretization import StructuredGrid
    from flopy.utils.gridgen import Gridgen
    d0 = Q_L / Q_N0
    base = StructuredGrid(delr=np.full(Q_N0, d0), delc=np.full(Q_N0, d0), nlay=nlay,
                          top=np.full((Q_N0, Q_N0), top), botm=np.array([np.full((Q_N0, Q_N0), b) for b in botm]))
    gws = Path(ws) / "_gridgen"
    gws.mkdir(parents=True, exist_ok=True)
    g = Gridgen(base, model_ws=str(gws), exe_name=find_exe("gridgen"))
    for k, levels in enumerate(levels_by_layer):
        for rad, lev in levels:
            sq = [(xw - rad, yw - rad), (xw - rad, yw + rad), (xw + rad, yw + rad), (xw + rad, yw - rad),
                  (xw - rad, yw - rad)]
            g.add_refinement_features([[sq]], "polygon", lev, [k])
    g.build(verbose=False)
    gp = g.get_gridprops_disu6()           # repair_asymmetry=True: MF6 stops on asymmetric HWVA (P14)
    gnc = g.get_gridprops_gnc6(dis_type="disu")
    return gp, gnc, [int(n) for n in g.get_nodelay()]


# ---- route 4: nested parent/child grid -> DISV layout -> DISU; ghost nodes from flopy get_gnc -------------
def nested_layout():
    from flopy.discretization import StructuredGrid
    from flopy.utils.cvfdutil import get_disv_gridprops, gridlist_to_verts
    d0 = Q_L / Q_N0
    i0, i1, r = N_CHILD
    idm = np.ones((1, Q_N0, Q_N0), int)
    idm[0, i0:i1, i0:i1] = 0                                # parent cells under the child: removed
    parent = StructuredGrid(delr=np.full(Q_N0, d0), delc=np.full(Q_N0, d0), idomain=idm)
    nc = (i1 - i0) * r
    child = StructuredGrid(delr=np.full(nc, d0 / r), delc=np.full(nc, d0 / r), xoff=i0 * d0,
                           yoff=Q_L - i1 * d0, idomain=np.ones((1, nc, nc), int))
    verts, iverts = gridlist_to_verts([parent, child])
    gp = get_disv_gridprops(verts, iverts)
    return gp["vertices"], gp["cell2d"]


def gnc_for(kw):
    """GNC kwargs from flopy.utils.gnc.get_gnc for a DISU grid (horizontal ghost nodes only).
    PITFALL: MF6 does not check the weights: sum 1.0 or 1.5 ran normally (linear-field error
    0.053 / 0.087 m vs 4e-15 correct), and n/m swapped 0.053 m (SKILL.md P3); check_disu tests
    that each ghost node lines up with cell m's centre."""
    from flopy.discretization import UnstructuredGrid
    from flopy.utils.gnc import get_gnc, get_gridprops_gnc6
    xy = np.array([[v[1], v[2]] for v in kw["vertices"]], float)
    iverts = [[int(v) for v in r[4:4 + int(r[3])]] for r in kw["cell2d"]]
    ug = UnstructuredGrid(vertices=[[i, x, y] for i, (x, y) in enumerate(xy)], iverts=iverts,
                          xcenters=np.array([r[1] for r in kw["cell2d"]]), ycenters=np.array([r[2] for r in kw["cell2d"]]),
                          top=np.asarray(kw["top"]), botm=np.asarray(kw["bot"]), ncpl=[kw["nodes"]])
    rec = get_gnc(ug, iac=kw["iac"], ja=kw["ja"], ihc=kw["ihc"])
    return get_gridprops_gnc6(rec, dis_type="disu", iac=kw["iac"], ja=kw["ja"])


# ------------------------------------------------------------------ models
def base_sim(ws, exe):
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    # PITFALL: implicit GNC and XT3D make the matrix non-symmetric: BICGSTAB. With CG MF6 stops
    # ("ASYMMETRIC COEFFICIENT MATRIX ... USE BICGSTAB", SKILL.md P18); explicit GNC also runs with CG.
    flopy.mf6.ModflowIms(sim, complexity="COMPLEX", linear_acceleration="BICGSTAB",
                         outer_dvclose=1e-8, inner_dvclose=1e-10, inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    return sim, gwf


def add_oc(gwf):
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])


def add_disu(gwf, kw):
    # PITFALL: TOP, BOT and AREA are per NODE (arrays of length nodes), not per layer. AREA feeds
    # RCH/EVT/STO: area = 1 everywhere ran normally, max |dh| 0.350 m (SKILL.md P6). A layer-1-only top
    # (ncpl values) raises in flopy; a scalar top puts every node at the model top and MF6 stops (P19).
    # PITFALL: HWVA is the face WIDTH for IHC=1 and the horizontal AREA for IHC=0: the width on a
    # vertical connection ran normally, max |dh| 0.379 m (SKILL.md P1). IHC=1 on a vertical connection
    # crashes MF6 with "forrtl: error (65): floating invalid" and no ERROR REPORT (P20).
    # PITFALL: JA is 0-based in flopy with each node's OWN number first; 1-based JA gives
    # "Cell 1 must have its first connection be itself" (P15).
    kw = {k: v for k, v in kw.items() if k not in ("nlay",)}
    flopy.mf6.ModflowGwfdisu(gwf, **kw)


def build_structured(ws: Path, exe: str, disu: bool, pinch: bool, connect_through=True, edit=None):
    """dis2disu and pinchout modes (and their DIS twins). edit(kw) may modify the DISU kwargs (tests)."""
    sim, gwf = base_sim(ws, exe)
    nlay, nrow, ncol = S_NLAY, S_NROW, S_NCOL
    botm = np.array([np.full((nrow, ncol), b) for b in S_BOTM])
    active = np.ones((nlay, nrow, ncol), bool)
    if pinch:
        botm[1][S_WINDOW] = botm[0][S_WINDOW]          # aquitard thickness 0 in the window
        active[1][S_WINDOW] = False
    if not disu:
        idomain = np.where(active, 1, -1)              # DIS: IDOMAIN -1 = vertical pass-through
        flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=S_D, delc=S_D, top=S_TOP,
                                botm=botm, idomain=idomain)
        cid = lambda k, i, j: (k, i, j)                                              # noqa: E731
        kk, k33 = S_K, S_K33
    else:
        if pinch:
            v, c2d = structured_disv(nrow, ncol, S_D)
            kw, node = disv_to_disu(v, c2d, np.full(nrow * ncol, S_TOP), botm.reshape(nlay, -1),
                                    active=active.reshape(nlay, -1), connect_through=connect_through)
            node = node.reshape(nlay, nrow, ncol)
        else:
            kw, node = dis_as_disu()
        if edit is not None:
            kw = edit(kw)
        add_disu(gwf, kw)
        # PITFALL: DISU cellid = (node,). Keep the builder's node map; never pass (k, icell) (P10).
        cid = lambda k, i, j: (int(node[k, i, j]),)                                  # noqa: E731
        lay = np.array([k for k in range(nlay) for i in range(nrow) for j in range(ncol) if node[k, i, j] >= 0])
        kk, k33 = np.array(S_K)[lay], np.array(S_K33)[lay]       # NPF arrays are per node too
    flopy.mf6.ModflowGwfic(gwf, strt=S_HL)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=kk, k33=k33, save_specific_discharge=True)
    ok = (lambda k, i, j: True) if not disu else (lambda k, i, j: node[k, i, j] >= 0)
    chd = [[cid(k, i, 0), S_HL] for k in range(nlay) for i in range(nrow) if ok(k, i, 0)] + \
          [[cid(k, i, ncol - 1), S_HR] for k in range(nlay) for i in range(nrow) if ok(k, i, ncol - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD-1")
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[cid(0, i, j), S_RCH] for i in range(nrow) for j in range(ncol)],
                            pname="RCH-1")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[cid(*S_WELL), S_Q]], pname="WEL-1")
    add_oc(gwf)
    return sim


def build_quadtree(ws: Path, exe: str, gnc: str, xt3d: bool, grid: str = "gridgen", edit_gnc=None):
    sim, gwf = base_sim(ws, exe)
    if grid == "gridgen":
        kw, gk, _ = gridgen_disu(ws, 1, Q_TOP, [Q_BOT], [Q_LEVELS], *Q_WELL_XY)
        xw, yw = Q_WELL_XY
    else:
        v, c2d = nested_layout()
        kw, _ = disv_to_disu(v, c2d, np.full(len(c2d), Q_TOP), np.full((1, len(c2d)), Q_BOT))
        gk = gnc_for(kw)
        xw, yw = N_WELL_XY
    add_disu(gwf, kw)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    # PITFALL: XT3D and GNC cannot be combined (MF6 stops, SKILL.md P18). On this quadtree, linear-field
    # error: none 0.0185 m, GNC 4e-15, XT3D 4e-15; Thiem: none 0.82 %, GNC 0.34 %, XT3D 1.15 % (P4).
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, xt3doptions=xt3d, save_specific_discharge=True)
    if gnc != "none" and gk["numgnc"] > 0:
        if edit_gnc is not None:
            gk = edit_gnc(gk)
        flopy.mf6.ModflowGwfgnc(gwf, explicit=(gnc == "explicit"), **gk)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(n,), H0] for n in perimeter_nodes(kw, Q_L)], pname="CHD-1")
    # The well-cell head is the Thiem head at r_eq = 0.20*dx for a square cell, not the bore head.
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(node_of_point(kw, xw, yw),), Q_WELL]], pname="WEL-1")
    add_oc(gwf)
    return sim


def build_layered(ws: Path, exe: str, gnc: str, xt3d: bool, top_level: int):
    sim, gwf = base_sim(ws, exe)
    top_levels = [lv for lv in Q_LEVELS if lv[1] <= top_level]
    kw, gk, nodelay = gridgen_disu(ws, 2, L_TOP, L_BOTM, [top_levels, Q_LEVELS], *Q_WELL_XY)
    add_disu(gwf, kw)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, k33=L_K33, xt3doptions=xt3d, save_specific_discharge=True)
    if gnc != "none" and gk["numgnc"] > 0:
        flopy.mf6.ModflowGwfgnc(gwf, explicit=(gnc == "explicit"), **gk)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(n,), H0] for n in perimeter_nodes(kw, Q_L)], pname="CHD-1")
    zw = 0.5 * (L_BOTM[0] + L_BOTM[1])                   # well in layer 2: pick the node by elevation
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(node_of_point(kw, *Q_WELL_XY, z=zw),), Q_WELL]], pname="WEL-1")
    add_oc(gwf)
    print(f"layered: nodes per layer {nodelay}")
    return sim


def build_layered_ref(ws: Path, exe: str):
    """DIS twin of the layered mode: 10 m cells, with the same 80 m perimeter ring so that the CHD
    heads sit 40 m inside the edge, as in the DISU model (otherwise 0.014 m of the difference is
    only the boundary position)."""
    sim, gwf = base_sim(ws, exe)
    d0 = Q_L / Q_N0
    dd = np.r_[d0, np.full(int((Q_L - 2 * d0) / 10.0), 10.0), d0]
    n = len(dd)
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=n, ncol=n, delr=dd, delc=dd, top=L_TOP, botm=L_BOTM)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, k33=L_K33)
    edge = [(k, i, j) for k in range(2) for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[c, H0] for c in edge], pname="CHD-1")
    i, j = gwf.modelgrid.intersect(*Q_WELL_XY)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(1, i, j), Q_WELL]], pname="WEL-1")
    add_oc(gwf)
    return sim


def run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        # PITFALL: never swallow this; DISU connection errors are listed at the end of mfsim.lst / buff.
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    return sim


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="quadtree", choices=["dis2disu", "quadtree", "layered", "pinchout"])
    ap.add_argument("--grid", default="gridgen", choices=["gridgen", "nested"], help="quadtree mode only")
    ap.add_argument("--gnc", default="implicit", choices=["implicit", "explicit", "none"])
    ap.add_argument("--xt3d", action="store_true", help="NPF XT3D (only with --gnc none: MF6 rejects both)")
    ap.add_argument("--top-level", type=int, default=2, help="layered: refinement level of the upper layer (0-3)")
    ap.add_argument("--ws", default="disu_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    ws = Path(a.ws)
    ws.mkdir(parents=True, exist_ok=True)
    exe = os.path.abspath(a.exe) if os.path.exists(a.exe) else a.exe
    gnc = "none" if a.xt3d else a.gnc
    if a.mode == "dis2disu":
        sim = run(build_structured(ws, exe, disu=True, pinch=False))
        run(build_structured(ws / "ref", exe, disu=False, pinch=False))
    elif a.mode == "pinchout":
        sim = run(build_structured(ws, exe, disu=True, pinch=True))
        run(build_structured(ws / "ref", exe, disu=False, pinch=True))
    elif a.mode == "quadtree":
        sim = run(build_quadtree(ws, exe, gnc, a.xt3d, a.grid))
    else:
        sim = run(build_layered(ws, exe, gnc, a.xt3d, a.top_level))
        run(build_layered_ref(ws / "ref", exe))
    # PITFALL: DISU heads are (1, 1, nodes). mf6_read.value_at does not handle DISU and its cellid
    # returns a wrong 2-tuple: read values with tools_disu (value_at with z= / nodes=, P11).
    h = sim.get_model(GWF).output.head().get_data()
    print(f"mode={a.mode} nodes={h.size} head shape={h.shape} min={h.min():.4f} max={h.max():.4f} gnc={gnc} xt3d={a.xt3d}")


if __name__ == "__main__":
    main()
