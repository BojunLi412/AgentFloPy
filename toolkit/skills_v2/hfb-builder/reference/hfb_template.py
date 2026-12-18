"""Verified HFB (horizontal flow barrier) template (MF6 6.8.1, flopy 3.11.0). Copy and edit; do not import.

Units: meters and DAYS. K in m/d (m/s * 86400). HYDCHR = K_wall / b_wall in 1/d (NOT K; details.md P2).
Pass EVERY array explicitly: flopy writes silent defaults for omitted ones (gwf-builder P11).

Modes (see SKILL.md decision table):
  "series"          1 row x 101 columns, confined, full-width slurry wall between columns 51 and 52
                    -> flow and head drop across the wall vs the series resistance
                       q = dH / (L/K + b_wall/K_wall), wall drop = q * b_wall / K_wall
  "partial"         plan view 100 x 50 cells, wall from the south edge over 60 % of the width,
                    water flows around its end            -> compare with "partial-lowk"
  "partial-lowk"    same, the wall as a 0.5 m column of cells with K = K_wall (the reference)
  "multilayer"      cross-section, 3 layers, cutoff wall through layers 1-2 only, flow passes under it
                                                          -> compare with "multilayer-lowk"
  "multilayer-lowk" same, the wall as a 0.5 m low-K column in layers 1-2 (the reference)
  "disv"            triangular DISV mesh of a 1000 x 100 m channel built with the wall line as a
                    constraint; barriers on the mesh edges on the line (pairs_along_line logic),
                    XT3D off (details.md P9)            -> same series resistance as "series"

Run:  python hfb_template.py --mode series --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

import flopy
import numpy as np

# ---------------------------------------------------------------- inputs (m, d)
K = 10.0                         # aquifer K, m/d (m/s * 86400)
B_AQ = 10.0                      # layer thickness, m (series, partial, disv)
H_LEFT, H_RIGHT = 20.0, 10.0     # CHD heads, m
K_WALL = 1.0e-3                  # wall K, m/d. PITFALL: 1e-8 m/s is 8.64e-4 m/d, convert first (P3)
B_WALL = 0.5                     # wall thickness, m
HYDCHR = K_WALL / B_WALL         # 2e-3 1/d. PITFALL: hydchr = K/b, never K itself (P2)
DX = 10.0                        # cell size, m
NCOL, NROW = 100, 50             # plan view (partial): 1000 m x 500 m
X_WALL = 500.0                   # wall position, m from the west edge
Y_WALL_END = 300.0               # partial wall: from y = 0 (south edge) to y = 300 m (60 % of the width)
ML_TOP, ML_BOTM = 30.0, [20.0, 10.0, 0.0]
ML_HL, ML_HR = 40.0, 30.0        # multilayer CHD heads: above the top, all layers confined and saturated
ML_WALL_LAYERS = [0, 1]          # cutoff wall through layers 1-2 of 3
SIM, GWF = "sim", "gwf"


def base(ws: Path, exe: str, complexity: str = "SIMPLE"):
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    # PITFALL: time_units is a label only; K and hydchr must already be per day.
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity=complexity, linear_acceleration="BICGSTAB", outer_maximum=200,
                         inner_maximum=300, outer_dvclose=1e-8, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    return sim, gwf


def add_oc(gwf):
    # HFB has no budget term: its effect is in FLOW-JA-FACE, so save the budget file (P13).
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])


def add_hfb(gwf, pairs, hydchr):
    """pairs: [(cellid1, cellid2)], 0-based. One entry per cell FACE.
    PITFALL: cellid1/cellid2 order does not matter, but listing a face twice (also as (b, a)) puts two
    walls in series: resistance doubled, no warning (P4).
    PITFALL: the two cells must share a face; MF6 stops on other pairs (P14). A pair of vertically
    adjacent cells IS accepted and blocks VERTICAL flow (P6).
    PITFALL: hydchr < 0 is a MULTIPLIER of the cell-to-cell conductance, not a resistance (P1)."""
    spd = [(c1, c2, hydchr) for c1, c2 in pairs]
    flopy.mf6.ModflowGwfhfb(gwf, maxhfb=len(spd), stress_period_data={0: spd}, print_input=True)
    return spd


def chd_ends(gwf, nlay, nrow, ncol, hl=H_LEFT, hr=H_RIGHT):
    rec = [[(k, i, 0), hl] for k in range(nlay) for i in range(nrow)]
    rec += [[(k, i, ncol - 1), hr] for k in range(nlay) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=rec, pname="CHD-1")


def wall_columns(lowk: bool):
    """delr and the index of the wall column. HFB model: 10 m columns, the wall on the face at X_WALL.
    Low-K reference: the two columns next to X_WALL shrink by B_WALL/2 and a B_WALL-wide wall column
    sits between them (the aquifer loses only B_WALL of length)."""
    n_left = int(round(X_WALL / DX))
    if not lowk:
        return np.full(NCOL, DX), n_left                      # barrier between columns n_left-1 and n_left
    d = [DX] * (n_left - 1) + [DX - B_WALL / 2, B_WALL, DX - B_WALL / 2] + [DX] * (NCOL - n_left - 1)
    return np.array(d), n_left                                # wall column index n_left


def build_series(ws, exe, hydchr):
    sim, gwf = base(ws, exe)
    ncol = 101                                                 # CHD centres at x = 5 and 1005: L = 1000 m
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=ncol, delr=DX, delc=DX, top=B_AQ, botm=[0.0])
    flopy.mf6.ModflowGwfic(gwf, strt=H_LEFT)
    # PITFALL: icelltype=1 scales the barrier by the SATURATED thickness (mean of the two cells;
    # upstream with NEWTON) (P7). Confined here.
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, k33=K, save_specific_discharge=True)
    chd_ends(gwf, 1, 1, ncol)
    pairs = [((0, 0, 50), (0, 0, 51))]                         # wall on the face x = 510 m
    add_hfb(gwf, pairs, hydchr)
    add_oc(gwf)
    return sim, pairs


def build_partial(ws, exe, hydchr, lowk):
    sim, gwf = base(ws, exe)
    delr, jw = wall_columns(lowk)
    ncol = delr.size
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW, ncol=ncol, delr=delr, delc=DX, top=B_AQ, botm=[0.0])
    flopy.mf6.ModflowGwfic(gwf, strt=H_LEFT)
    rows = [i for i in range(NROW) if NROW * DX - (i + 0.5) * DX < Y_WALL_END]   # y from the SOUTH edge
    k = np.full((1, NROW, ncol), K)
    pairs = []
    if lowk:
        # PITFALL: a low-K cell must be as wide as the wall. K_WALL in a 10 m cell is a wall 20x too
        # resistant (P10); the equivalent-cell K is DX / (B_WALL/K_WALL + (DX - B_WALL)/K).
        k[0, rows, jw] = K_WALL
    else:
        # PITFALL: a wall along a row/column line is one pair per row; a DIAGONAL or curved wall needs the
        # full staircase (both faces of each step) with per-face hydchr: tools_hfb.barriers_along_line (P5).
        pairs = [((0, i, jw - 1), (0, i, jw)) for i in rows]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k, save_specific_discharge=True)
    chd_ends(gwf, 1, NROW, ncol)
    if pairs:
        add_hfb(gwf, pairs, hydchr)
    add_oc(gwf)
    return sim, pairs


def build_multilayer(ws, exe, hydchr, lowk):
    sim, gwf = base(ws, exe)
    delr, jw = wall_columns(lowk)
    ncol = delr.size
    nlay = len(ML_BOTM)
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=ncol, delr=delr, delc=DX, top=ML_TOP, botm=ML_BOTM)
    flopy.mf6.ModflowGwfic(gwf, strt=ML_HL)
    k = np.full((nlay, 1, ncol), K)
    pairs = []
    if lowk:
        for L in ML_WALL_LAYERS:
            k[L, 0, jw] = K_WALL
    else:
        # PITFALL: HFB acts only on the listed faces. A wall "keyed into the aquitard" must list every
        # layer down to it; the unlisted layer 3 carries the flow under the wall (P8).
        pairs = [((L, 0, jw - 1), (L, 0, jw)) for L in ML_WALL_LAYERS]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k, save_specific_discharge=True)
    chd_ends(gwf, nlay, 1, ncol, ML_HL, ML_HR)
    if pairs:
        add_hfb(gwf, pairs, hydchr)
    add_oc(gwf)
    return sim, pairs


def find_exe(name):
    """Grid-generator binary: PATH first, then the python env's bin (as disv-builder find_exe)."""
    exe = shutil.which(name)
    cand = Path(sys.executable).parent / name
    if cand.exists():
        exe = str(cand)
    if exe is None:
        raise SystemExit(f"{name} binary not found next to {sys.executable} or on PATH")
    return exe


def build_disv(ws, exe, hydchr, xt3d=False):
    from flopy.utils.triangle import Triangle
    L, W = 1000.0, 100.0
    tws = Path(ws) / "_triangle"
    tws.mkdir(parents=True, exist_ok=True)
    tri = Triangle(model_ws=str(tws), exe_name=find_exe("triangle"), maximum_area=None, angle=30)
    tri.add_polygon([(0.0, 0.0), (0.0, W), (L, W), (L, 0.0)])
    # PITFALL: HFB sits on cell FACES. Put the wall line into the mesh as a constraint (here the
    # outline of the left half) so edges lie on it; otherwise it becomes a zig-zag (P5).
    tri.add_polygon([(0.0, 0.0), (0.0, W), (X_WALL, W), (X_WALL, 0.0)])
    tri.add_region((0.25 * L, 0.5 * W), 0, maximum_area=150.0)
    tri.add_region((0.75 * L, 0.5 * W), 1, maximum_area=150.0)
    tri.build(verbose=False)
    verts, cell2d = tri.get_vertices(), tri.get_cell2d()
    xy = {v[0]: (v[1], v[2]) for v in verts}
    xc = {c[0]: c[1] for c in cell2d}
    # PITFALL: a triangle's centroid is not on the perpendicular bisector: without XT3D the linear
    # field has small errors, but XT3D + HFB is WORSE (head error 1.07 m) (P9). XT3D off here.
    sim, gwf = base(ws, exe, "COMPLEX" if xt3d else "SIMPLE")
    n = len(cell2d)
    flopy.mf6.ModflowGwfdisv(gwf, nlay=1, ncpl=n, nvert=len(verts), vertices=verts, cell2d=cell2d,
                             top=B_AQ, botm=[0.0])
    flopy.mf6.ModflowGwfic(gwf, strt=H_LEFT)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, k33=K, xt3doptions=xt3d, save_specific_discharge=True)
    # shared edges lying on x = X_WALL -> barrier pairs (k, icell2d)
    edges = {}
    for c in cell2d:
        iv = list(c[4:])
        for a, b in zip(iv, iv[1:] + iv[:1]):
            if a != b:
                edges.setdefault(tuple(sorted((a, b))), []).append(c[0])
    pairs = []
    for (a, b), cs in edges.items():
        if len(cs) == 2 and abs(xy[a][0] - X_WALL) < 1e-6 and abs(xy[b][0] - X_WALL) < 1e-6:
            c1, c2 = sorted(cs, key=lambda c: xc[c])
            pairs.append(((0, c1), (0, c2)))                  # PITFALL: DISV cellid is (k, icell2d)
    # CHD at the boundary cells with the exact 1D heads at their centres (boundaries at x = 0 and L)
    q = (H_LEFT - H_RIGHT) / (L / K + 1.0 / hydchr) if hydchr > 0 else 0.0

    def h_exact(x):
        return H_LEFT - q * x / K if x < X_WALL else H_RIGHT + q * (L - x) / K
    bnd = [c[0] for c in cell2d if any(abs(xy[v][0]) < 1e-6 or abs(xy[v][0] - L) < 1e-6 for v in c[4:])]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i), h_exact(xc[i])] for i in bnd], pname="CHD-1")
    add_hfb(gwf, pairs, hydchr)
    add_oc(gwf)
    return sim, pairs


def barrier_flow(ws: Path, pairs):
    """Total flow through the listed faces (cellid1 -> cellid2), from FLOW-JA-FACE (HFB has no budget term)."""
    grb = next(ws.glob(f"{GWF}.dis*.grb"))
    g = flopy.mf6.utils.MfGrdFile(str(grb), verbose=False)
    shape = (g.nlay, g.nrow, g.ncol) if g.grid_type == "DIS" else (g.nlay, g.ncpl)
    ia, ja = g.ia, g.ja
    fja = flopy.utils.CellBudgetFile(str(ws / f"{GWF}.cbc"), precision="double").get_data(text="FLOW-JA-FACE")[-1].ravel()
    tot = 0.0
    for c1, c2 in pairs:
        n, m = np.ravel_multi_index(c1, shape), np.ravel_multi_index(c2, shape)
        p = [q for q in range(ia[n] + 1, ia[n + 1]) if ja[q] == m][0]
        tot += -fja[p]                                         # FLOW-JA-FACE is flow INTO n from m
    return tot


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="series",
                    choices=["series", "partial", "partial-lowk", "multilayer", "multilayer-lowk", "disv"])
    ap.add_argument("--ws", default="hfb_ws")
    ap.add_argument("--exe", default="mf6")
    ap.add_argument("--hydchr", type=float, default=HYDCHR, help="override (1/d) to test mistakes")
    ap.add_argument("--xt3d", action="store_true", help="disv mode: XT3D on (to see P9)")
    a = ap.parse_args()
    ws = Path(a.ws)
    if a.mode == "series":
        sim, pairs = build_series(ws, a.exe, a.hydchr)
    elif a.mode.startswith("partial"):
        sim, pairs = build_partial(ws, a.exe, a.hydchr, a.mode.endswith("lowk"))
    elif a.mode.startswith("multilayer"):
        sim, pairs = build_multilayer(ws, a.exe, a.hydchr, a.mode.endswith("lowk"))
    else:
        sim, pairs = build_disv(ws, a.exe, a.hydchr, a.xt3d)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    gwf = sim.get_model(GWF)
    chd = gwf.output.budget().get_data(text="CHD")[-1]["q"]
    qin = float(chd[chd > 0].sum())
    qb = barrier_flow(ws, pairs) if pairs else float("nan")
    h = gwf.output.head().get_data()
    extra = ""
    if a.mode in ("series",):
        extra = f" h(col51)={h[0, 0, 50]:.4f} h(col52)={h[0, 0, 51]:.4f} jump={h[0, 0, 50] - h[0, 0, 51]:.4f}"
    print(f"mode={a.mode}  CHD inflow={qin:.4f} m3/d  barrier flow={qb:.4f} m3/d  nbarriers={len(pairs)}{extra}")


if __name__ == "__main__":
    main()
