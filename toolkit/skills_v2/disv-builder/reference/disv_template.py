"""Verified GWF-on-DISV template (MF6 6.8.1, flopy 3.11.0). Copy and edit; do not import.

Units: meters and DAYS throughout (K in m/d, Q in m3/d, recharge in m/d).
DISV = one 2D cell layout (CELL2D + VERTICES) repeated in every layer. Cellids are
(layer, icell2d), never (layer, row, col). Heads come back as (nlay, 1, ncpl).

Grid routes (flopy's standard tools; env has shapely 2.1.2, pyshp 3.1.6, geopandas 1.2.0):
  flopy.utils.gridgen.Gridgen     quadtree refinement: add_refinement_features, build, get_gridprops_disv
  flopy.utils.triangle.Triangle   add_polygon / add_region / get_cell2d, then
  flopy.utils.voronoi.VoronoiGrid Voronoi cells centred on the triangle nodes
  flopy.utils.gridintersect.GridIntersect  wells (points), rivers (lines), zones (polygons)
  fallback: boxes_to_disv + quadtree_boxes (hand-built quadtree, no binary needed)
Binaries: find_exe() (PATH, then the python env's bin); always pass exe_name explicitly.

Modes (see SKILL.md decision table):
  "uniform"  2-layer 21x15 grid written as DISV in WS and as DIS in WS/ref -> heads identical
  "refined"  Gridgen quadtree (80 -> 10 m) around a pumping well, CHD perimeter -> Thiem
             (--grid handmade: the same quadtree built by hand)
  "voronoi"  Voronoi (or --cells triangle) grid from flopy Triangle regions, tilted regional
             gradient + well, XT3D on (--no-xt3d to see the error) -> fine DIS in WS/ref

Run:  python disv_template.py --mode refined --ws /path/to/ws --exe /path/to/mf6
Check: python ../scripts/check_disv.py WS ... (see SKILL.md section 3)
"""

from __future__ import annotations

import argparse
import os
import shutil
from pathlib import Path

import flopy
import numpy as np

# ---------------------------------------------------------------- inputs (m, d)
K = 10.0                         # m/d
TOP, BOT = 10.0, 0.0             # m, confined 1-layer modes: T = K*(TOP-BOT) = 100 m2/d
H0 = 20.0                        # m, perimeter head (refined mode), above TOP -> confined
Q_WELL = -500.0                  # m3/d; pumping is NEGATIVE in WEL

# uniform mode: 2 layers, CHD left/right in both, RCH on top, well in layer 2
U_NROW, U_NCOL, U_D = 15, 21, 50.0
U_TOP, U_BOTM = 30.0, [15.0, 0.0]
U_HL, U_HR, U_RCH, U_Q = 40.0, 35.0, 5e-4, -300.0

# refined mode: 2000 m square, 25 x 80 m base cells, quadtree levels 40/20/10 m
R_L, R_N0 = 2000.0, 25
R_LEVELS = [(400.0, 1), (160.0, 2), (60.0, 3)]   # (distance to well, level); level 3 = 10 m
R_WELL = (1005.0, 1005.0)                          # centre of a 10 m cell

# voronoi mode: 1000 m square, tilted linear regional head + well
V_L = 1000.0
V_WELL = (505.0, 505.0)          # also the centre of a 10 m cell in the WS/ref DIS
V_GRAD = (-0.002, -0.001)        # dh/dx, dh/dy: flow toward +x, +y, oblique to any grid axis
V_Q = -300.0
V_REF_D = 10.0                   # m, reference DIS cell size

SIM, GWF = "sim", "gwf"


def h_regional(x, y):
    return H0 + V_GRAD[0] * np.asarray(x) + V_GRAD[1] * np.asarray(y)


# ------------------------------------------------------------------ grid builders
def _key(x, y):
    return (round(float(x), 6), round(float(y), 6))


def boxes_to_disv(boxes):
    """Axis-aligned boxes (x0, y0, size) -> (vertices, cell2d) for flopy DISV.

    PITFALL: vertices go CLOCKWISE (y up), starting anywhere. Counter-clockwise ->
    MF6 6.8.1 stops with "Calculated CELL2D area less than zero" (SKILL.md P11).
    PITFALL: a coarse cell next to two fine cells must list the fine cells' shared
    corner (the "hanging" mid-edge vertex). Without it MF6 finds no shared edge and
    the cells are NOT connected: a silent internal no-flow barrier (SKILL.md P2).
    The polygon may be closed (first vertex repeated) or open; MF6 accepts both.
    PITFALL: flopy wants 0-based vertex and cell numbers; it writes 1-based to the .disv file (P12).
    """
    corners = set()
    for x0, y0, s in boxes:
        for dx in (0, s):
            for dy in (0, s):
                corners.add(_key(x0 + dx, y0 + dy))
    vid = {k: i for i, k in enumerate(sorted(corners))}
    cell2d = []
    for ic, (x0, y0, s) in enumerate(boxes):
        h = 0.5 * s
        ring = [(x0, y0 + s), (x0 + h, y0 + s), (x0 + s, y0 + s), (x0 + s, y0 + h),
                (x0 + s, y0), (x0 + h, y0), (x0, y0), (x0, y0 + h)]   # clockwise from top-left
        iv = [vid[_key(*p)] for p in ring if _key(*p) in vid]           # mid-edge only if it exists
        cell2d.append([ic, x0 + h, y0 + h, len(iv)] + iv)
    vertices = [[i, k[0], k[1]] for k, i in vid.items()]
    vertices.sort()
    return vertices, cell2d


def structured_boxes(nrow, ncol, d, y_top=None):
    """Row-major boxes, row 0 at the NORTH edge, so icell2d = i*ncol + j matches DIS (i, j)."""
    y_top = nrow * d if y_top is None else y_top
    return [(j * d, y_top - (i + 1) * d, d) for i in range(nrow) for j in range(ncol)]


def quadtree_boxes(L, n0, xw, yw, levels):
    """Split base cells whose nearest point is within `dist` of (xw, yw) down to `level`,
    then enforce 2:1 balance (neighbouring cells differ by at most one level)."""
    d0 = L / n0
    cells = [(j * d0, i * d0, d0) for i in range(n0) for j in range(n0)]

    def dist(c):
        x0, y0, s = c
        return np.hypot(max(x0 - xw, 0, xw - x0 - s), max(y0 - yw, 0, yw - y0 - s))

    def split(c):
        x0, y0, s = c
        h = s / 2
        return [(x0, y0, h), (x0 + h, y0, h), (x0, y0 + h, h), (x0 + h, y0 + h, h)]

    for rad, lev in levels:
        out = []
        for c in cells:
            stack = [c]
            while stack:
                cc = stack.pop()
                if cc[2] > d0 / 2**lev + 1e-9 and dist(cc) < rad:
                    stack.extend(split(cc))
                else:
                    out.append(cc)
        cells = out
    while True:                                   # 2:1 balance
        a = np.array(cells)
        x0, y0, s = a[:, 0], a[:, 1], a[:, 2]
        todo = set()
        for i in range(len(a)):
            ox = np.minimum(x0[i] + s[i], x0 + s) - np.maximum(x0[i], x0)
            oy = np.minimum(y0[i] + s[i], y0 + s) - np.maximum(y0[i], y0)
            touch = ((ox > 1e-9) & (np.abs(oy) < 1e-9)) | ((oy > 1e-9) & (np.abs(ox) < 1e-9))
            if np.any(touch & (s < s[i] / 2 - 1e-9)):
                todo.add(i)
        if not todo:
            return cells
        cells = [c for i, c in enumerate(cells) if i not in todo] + \
                [q for i in todo for q in split(cells[i])]


def find_exe(name):
    """Path of a grid-generator binary (triangle, gridgen).

    1. shutil.which on PATH, but WITHOUT the directory that `import flopy` appends to
       os.environ["PATH"] (flopy.mbase.flopy_bin, the get-modflow folder): it may hold
       stale binaries, and flopy's default exe_name="gridgen"/"triangle" would pick them
       up silently when the env's bin is not first on PATH (SKILL.md P18).
    2. the directory of sys.executable (the env's bin, where triangle/gridgen live here).
    Always pass the result as exe_name explicitly."""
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


# ---- route 1: flopy Gridgen quadtree (standard) --------------------------------------
def gridgen_quadtree(ws, L, n0, xw, yw, levels):
    """Gridgen quadtree: base n0 x n0 grid, square refinement POLYGONS of half-width `rad`
    at `level` around (xw, yw). Returns (vertices, cell2d) for DISV.

    PITFALL: a single 'point' feature refines only the cell that contains the point: the
    10 m well cell sat among 20-40 m cells, Thiem error 4-8 % (SKILL.md P19). Use nested
    polygons (or lines for rivers) at decreasing levels, as here.
    PITFALL: model_ws defaults to "." (28 files written into the cwd): give a subfolder.
    Gridgen polygons are CLOSED (first vertex repeated) and clockwise; MF6 accepts them."""
    from flopy.discretization import StructuredGrid
    from flopy.utils.gridgen import Gridgen
    d0 = L / n0
    base = StructuredGrid(delr=np.full(n0, d0), delc=np.full(n0, d0), nlay=1,
                          top=np.full((n0, n0), TOP), botm=np.full((1, n0, n0), BOT))
    gws = Path(ws) / "_gridgen"
    gws.mkdir(parents=True, exist_ok=True)
    g = Gridgen(base, model_ws=str(gws), exe_name=find_exe("gridgen"))
    for rad, lev in levels:
        sq = [(xw - rad, yw - rad), (xw - rad, yw + rad), (xw + rad, yw + rad), (xw + rad, yw - rad),
              (xw - rad, yw - rad)]
        g.add_refinement_features([[sq]], "polygon", lev, range(1))
    g.build(verbose=False)          # standard route (needs geopandas: present in this env)
    gp = g.get_gridprops_disv()
    return gp["vertices"], gp["cell2d"]


# ---- route 2: flopy Triangle (+ VoronoiGrid) ------------------------------------------
def _circle(xc, yc, r, n=24):
    return [(xc + r * np.cos(2 * np.pi * k / n), yc + r * np.sin(2 * np.pi * k / n)) for k in range(n)]


def triangle_mesh(ws, L, xw, yw, zones=((150.0, 40.0), (40.0, 8.0)), far_area=800.0):
    """Triangle mesh of the square [0, L]^2 with a node at the well and nested circular
    refinement zones (radius, max triangle area in m2).

    PITFALL: leave Triangle(maximum_area=None) and give EVERY region its own area. A global
    maximum_area is passed as -a<value> and the add_region areas are ignored: 2142 instead
    of 6138 cells, Thiem error 7.2 % (SKILL.md P20).
    Order (VoronoiGrid relies on it): domain polygon first, then holes, then region polygons."""
    from flopy.utils.triangle import Triangle
    tws = Path(ws) / "_triangle"
    tws.mkdir(parents=True, exist_ok=True)
    tri = Triangle(model_ws=str(tws), exe_name=find_exe("triangle"), maximum_area=None, angle=30,
                   nodes=np.array([[xw, yw]]))            # node at the well -> Voronoi cell centred on it
    tri.add_polygon([(0.0, 0.0), (0.0, L), (L, L), (L, 0.0)])
    tri.add_region((1e-3 * L, 1e-3 * L), 0, maximum_area=far_area)
    for iz, (r, area) in enumerate(zones, start=1):
        tri.add_polygon(_circle(xw, yw, r))
        tri.add_region((xw, yw + 0.5 * r if iz == len(zones) else yw + 0.5 * (r + zones[iz][0])), iz,
                       maximum_area=area)
    tri.build(verbose=False)
    return tri


def triangle_disv(tri):
    """Triangle cells from Triangle.get_vertices/get_cell2d (clockwise, centre = centroid).
    PITFALL: centroids make the grid non-orthogonal: use NPF XT3D (SKILL.md P3)."""
    return tri.get_vertices(), tri.get_cell2d()


def voronoi_disv(tri):
    """Voronoi cells from flopy VoronoiGrid. Centre = generating point (orthogonal faces);
    PITFALL: keep it; the polygon centroid makes the faces non-orthogonal (SKILL.md P5).
    flopy lists unused (and duplicate-coordinate) triangle nodes in `vertices`: harmless."""
    from flopy.utils.voronoi import VoronoiGrid
    gp = VoronoiGrid(tri).get_disv_gridprops()
    return gp["vertices"], gp["cell2d"]


# ---- intersecting features with the grid ------------------------------------------------
def vertex_grid(vertices, cell2d):
    # PITFALL: pass ncpl (and top/botm); without them VertexGrid.ncpl is None and intersect fails.
    n = len(cell2d)
    return flopy.discretization.VertexGrid(vertices=vertices, cell2d=cell2d, nlay=1, ncpl=n,
                                           top=np.full(n, TOP), botm=np.full((1, n), BOT))


def cell_of_point(mg, x, y):
    """icell2d containing (x, y) via GridIntersect.
    PITFALL: a point outside the grid returns an EMPTY result (modelgrid.intersect raises);
    a point on a shared edge/vertex returns the lowest icell2d (SKILL.md P6)."""
    from flopy.utils.gridintersect import GridIntersect
    from shapely.geometry import Point
    r = GridIntersect(mg).intersect(Point(x, y), geo_dataframe=False)
    if len(r) == 0:
        raise ValueError(f"({x}, {y}) is outside the grid")
    return int(r.cellids[0])


def cells_along_line(mg, xy):
    """(icell2d, length in m) of a polyline (river, drain) for RIV/DRN conductance = C' * length.
    PITFALL: keep return_all_intersections=False (default). True assigns a segment lying on a
    shared edge to BOTH cells: length doubled, RIV inflow +31 % (SKILL.md P21)."""
    from flopy.utils.gridintersect import GridIntersect
    from shapely.geometry import LineString
    r = GridIntersect(mg).intersect(LineString(xy), geo_dataframe=False)
    return [(int(c), float(l)) for c, l in zip(r.cellids, r.lengths) if l > 0]


def boundary_cells(vertices, cell2d, L):
    """icell2d of cells with an edge on the square domain boundary [0, L]^2 (GridIntersect
    of the perimeter line; cells touching it only at a corner have length 0 and are skipped)."""
    return sorted({c for c, _ in cells_along_line(vertex_grid(vertices, cell2d),
                                                  [(0, 0), (0, L), (L, L), (L, 0), (0, 0)])})


# ------------------------------------------------------------------ models
def base_sim(ws, exe, name=SIM):
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    # PITFALL: XT3D makes the matrix non-symmetric -> BICGSTAB. Use COMPLEX: MODERATE failed to
    # converge on a triangle grid with XT3D + anisotropic K (SKILL.md P13). Tighten
    # inner_dvclose together with outer_dvclose.
    flopy.mf6.ModflowIms(sim, complexity="COMPLEX", linear_acceleration="BICGSTAB",
                         outer_dvclose=1e-7, inner_dvclose=1e-9)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    return sim, gwf


def add_oc(gwf):
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
                           printrecord=[("BUDGET", "ALL")])


def build_uniform(ws: Path, exe: str, structured: bool):
    sim, gwf = base_sim(ws, exe)
    nlay, ncpl = 2, U_NROW * U_NCOL
    if structured:
        flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=U_NROW, ncol=U_NCOL, delr=U_D, delc=U_D,
                                top=U_TOP, botm=U_BOTM)
        cid = lambda k, i, j: (k, i, j)                      # noqa: E731
    else:
        vertices, cell2d = boxes_to_disv(structured_boxes(U_NROW, U_NCOL, U_D))
        # PITFALL: top has shape (ncpl,), botm (nlay, ncpl); no row/col axes.
        flopy.mf6.ModflowGwfdisv(gwf, nlay=nlay, ncpl=ncpl, nvert=len(vertices), top=U_TOP,
                                 botm=[[b] * ncpl for b in U_BOTM], vertices=vertices, cell2d=cell2d)
        # PITFALL: DISV cellid is (layer, icell2d). Map (i, j) -> i*ncol + j yourself.
        # A 3-tuple (k, i, j) is NOT an error: flopy silently writes (k, i) and drops j,
        # so the well lands in icell2d i (SKILL.md P1).
        cid = lambda k, i, j: (k, i * U_NCOL + j)            # noqa: E731
    flopy.mf6.ModflowGwfic(gwf, strt=U_HL)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=[K, 2 * K], k33=[1.0, 1.0],
                            save_specific_discharge=True, save_saturation=True)
    chd = [[cid(k, i, 0), U_HL] for k in range(nlay) for i in range(U_NROW)] + \
          [[cid(k, i, U_NCOL - 1), U_HR] for k in range(nlay) for i in range(U_NROW)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD-1")
    rch = [[cid(0, i, j), U_RCH] for i in range(U_NROW) for j in range(U_NCOL)]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, pname="RCH-1")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[cid(1, 7, 12), U_Q]], pname="WEL-1")
    add_oc(gwf)
    return sim


def build_refined(ws: Path, exe: str, xt3d: bool, grid: str = "gridgen"):
    sim, gwf = base_sim(ws, exe)
    if grid == "gridgen":        # standard route: flopy Gridgen with nested refinement polygons
        vertices, cell2d = gridgen_quadtree(ws, R_L, R_N0, *R_WELL, R_LEVELS)
    else:                        # fallback without gridgen: same quadtree built by hand
        vertices, cell2d = boxes_to_disv(quadtree_boxes(R_L, R_N0, *R_WELL, R_LEVELS))
    ncpl = len(cell2d)
    flopy.mf6.ModflowGwfdisv(gwf, nlay=1, ncpl=ncpl, nvert=len(vertices), top=TOP, botm=[BOT],
                             vertices=vertices, cell2d=cell2d)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, xt3doptions=xt3d,
                            save_specific_discharge=True, save_saturation=True)
    edge = boundary_cells(vertices, cell2d, R_L)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, c), H0] for c in edge], pname="CHD-1")
    # PITFALL: find the well cell with GridIntersect (or modelgrid.intersect) -> icell2d. A point
    # on a shared edge/vertex returns the LOWEST icell2d: keep wells off faces (P6).
    # XT3D is on by default here: isotropic heads gain little on a 2:1 quadtree (P3), but PRT
    # travel times do (1.8 % -> 0.0 %, P9) and anisotropic K needs it (P4).
    # PITFALL: the well-cell head is the Thiem head at r_eq, which depends on the cell shape
    # (square 0.20*dx, Voronoi hexagon 0.18*sqrt(A), triangle 0.24-0.26*sqrt(A); SKILL.md P7).
    icw = cell_of_point(vertex_grid(vertices, cell2d), *R_WELL)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, icw), Q_WELL]], pname="WEL-1")
    add_oc(gwf)
    return sim


def build_voronoi(ws: Path, exe: str, xt3d: bool, cells: str):
    sim, gwf = base_sim(ws, exe)
    tri = triangle_mesh(ws, V_L, *V_WELL)
    vertices, cell2d = voronoi_disv(tri) if cells == "voronoi" else triangle_disv(tri)
    ncpl = len(cell2d)
    flopy.mf6.ModflowGwfdisv(gwf, nlay=1, ncpl=ncpl, nvert=len(vertices), top=TOP, botm=[BOT],
                             vertices=vertices, cell2d=cell2d)
    xc = np.array([c[1] for c in cell2d]); yc = np.array([c[2] for c in cell2d])
    flopy.mf6.ModflowGwfic(gwf, strt=h_regional(xc, yc))
    # PITFALL: non-orthogonal grids (triangles with centroids, quadtree hanging faces) need
    # XT3D for accurate heads/flows; without it the run is normal and the answer is off (P3).
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, xt3doptions=xt3d,
                            save_specific_discharge=True, save_saturation=True)
    # PITFALL: a CHD on an irregular grid fixes the head at the CELL CENTRE, which for
    # triangles lies inside the domain. Evaluate the boundary head at that centre (P8).
    # PITFALL: anisotropic K (k22 != k, angle1) on this grid needs XT3D (P4).
    edge = boundary_cells(vertices, cell2d, V_L)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, c), float(h_regional(xc[c], yc[c]))]
                                                     for c in edge], pname="CHD-1")
    icw = cell_of_point(vertex_grid(vertices, cell2d), *V_WELL)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, icw), V_Q]], pname="WEL-1")
    add_oc(gwf)
    return sim


def build_voronoi_ref(ws: Path, exe: str):
    """Fine DIS twin of the voronoi mode: same K, T, regional heads on the perimeter, well."""
    sim, gwf = base_sim(ws, exe)
    n = int(round(V_L / V_REF_D))
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=V_REF_D, delc=V_REF_D, top=TOP, botm=BOT)
    mg = gwf.modelgrid
    xc, yc = np.asarray(mg.xcellcenters), np.asarray(mg.ycellcenters)
    flopy.mf6.ModflowGwfic(gwf, strt=h_regional(xc, yc))
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True, save_saturation=True)
    edge = sorted({(i, j) for i in range(n) for j in (0, n - 1)} | {(i, j) for j in range(n) for i in (0, n - 1)})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, j), float(h_regional(xc[i, j], yc[i, j]))]
                                                     for i, j in edge], pname="CHD-1")
    i, j = mg.intersect(*V_WELL)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, i, j), V_Q]], pname="WEL-1")
    add_oc(gwf)
    return sim


def run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        # PITFALL: never swallow this; DISV geometry errors are at the end of mfsim.lst / buff.
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    return sim


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="uniform", choices=["uniform", "refined", "voronoi"])
    ap.add_argument("--cells", default="voronoi", choices=["voronoi", "triangle"], help="voronoi mode only")
    ap.add_argument("--grid", default="gridgen", choices=["gridgen", "handmade"],
                    help="refined mode: flopy Gridgen (default) or the hand-built quadtree fallback")
    ap.add_argument("--no-xt3d", action="store_true", help="turn XT3D off (to measure its effect)")
    ap.add_argument("--ws", default="disv_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    ws = Path(a.ws)
    ws.mkdir(parents=True, exist_ok=True)
    exe = os.path.abspath(a.exe) if os.path.exists(a.exe) else a.exe
    xt3d = not a.no_xt3d
    if a.mode == "uniform":
        sim = run(build_uniform(ws, exe, structured=False))
        run(build_uniform(ws / "ref", exe, structured=True))
    elif a.mode == "refined":
        sim = run(build_refined(ws, exe, xt3d, a.grid))
    else:
        sim = run(build_voronoi(ws, exe, xt3d, a.cells))
        run(build_voronoi_ref(ws / "ref", exe))
    # PITFALL: DISV heads are (nlay, 1, ncpl), not (nlay, nrow, ncol). Read values at (x, y)
    # with tools/mf6_read.py, which handles DISV (value_at, series_at, icell, cellid; P15).
    h = sim.get_model(GWF).output.head().get_data()
    ncpl = sim.get_model(GWF).modelgrid.ncpl
    print(f"mode={a.mode} ncpl={ncpl} head shape={h.shape} min={h.min():.4f} max={h.max():.4f} xt3d={xt3d}")


if __name__ == "__main__":
    main()
