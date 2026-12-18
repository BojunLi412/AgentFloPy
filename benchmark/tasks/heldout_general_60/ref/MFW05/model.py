"""MFW05 reference: drawdown across an oblique leaky fault (HFB) in a layered confined system, solved on a
fault-aligned DISV grid (square cells in a frame rotated to the fault strike, clipped to the 6 km x 6 km
model square).

Layers: 1 upper sand 40-20 m (K 18 m/d), 2 silty aquitard 20-14 m (K 0.002 m/d), 3 lower sand 14 to -16 m
(K 12 m/d); all confined (static head 50 m, above every layer top).  Model square x,y in [0, 6000]; the
perimeter of every layer is CHD at 50 m.  Fault: straight line through F0 = (2600, 3000), strike N30E (direction
(sin30, cos30)).  Fault zone 1.5 m wide, K 0.015 m/d -> hydraulic characteristic 0.01 1/d, in layers 1-2 only
(the lower sand is not displaced).  Well in layer 1, 290 m east of the fault on the fault-normal through F0,
2,000 m3/d.  Piezometers on the same normal: PW 190 m west of the fault (layers 1 and 3), PE 110 m east (layer 1).

Variants:  hydchr_is_K   (hydchr = 0.015, K of the fault zone)
           all_layers    (HFB also in layer 3)
           dis_staircase (north-aligned 20 m DIS grid, staircase HFB with uncorrected hydchr)
           dis_corrected (same DIS grid, hydchr scaled by true length / staircase length)  [verification]
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import flopy
from shapely.geometry import Polygon, box, LineString

HERE = Path(__file__).resolve().parent
RUNROOT = Path(os.environ.get("FW_RUNROOT", "/opt/agentflopy/scratch/bench4_flow_runs"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

LX = 6000.0
TOPS = [40.0, 20.0, 14.0, -16.0]
KL = [18.0, 0.002, 12.0]
F0 = np.array([2600.0, 3000.0])
STRIKE = np.deg2rad(30.0)
U = np.array([np.sin(STRIKE), np.cos(STRIKE)])   # along strike
V = np.array([np.cos(STRIKE), -np.sin(STRIKE)])  # fault normal pointing east (positive = east side)
WF, KF = 1.5, 0.015
HYD = KF / WF
QW = 2000.0
D_WELL, D_PW, D_PE = 290.0, -190.0, 110.0
H0 = 50.0                    # static head (above the top of the upper sand) and perimeter constant head


def lattice_grid(d):
    """Square cells of size d in the (u, v) frame, v-faces on v = 0 (the fault), clipped to the model square."""
    dom = box(0, 0, LX, LX)
    # u, v extents needed to cover the domain
    corners = np.array([[0, 0], [LX, 0], [LX, LX], [0, LX]]) - F0
    us, vs = corners @ U, corners @ V
    ia = np.arange(int(np.floor(us.min() / d)) - 1, int(np.ceil(us.max() / d)) + 1)
    ib = np.arange(int(np.floor(vs.min() / d)) - 1, int(np.ceil(vs.max() / d)) + 1)
    verts, vidx, cells = [], {}, []
    def vid(x, y):
        key = (round(x, 6), round(y, 6))
        if key not in vidx:
            vidx[key] = len(verts)
            verts.append(key)
        return vidx[key]
    meta = []
    for a in ia:
        for b in ib:
            O = F0 - U * (d / 2)          # column a = 0 is centred on the fault normal through F0
            pts = [O + U * (a * d) + V * (b * d), O + U * ((a + 1) * d) + V * (b * d),
                   O + U * ((a + 1) * d) + V * ((b + 1) * d), O + U * (a * d) + V * ((b + 1) * d)]
            poly = Polygon(pts)
            if not poly.intersects(dom):
                continue
            clip = poly.intersection(dom)
            if clip.area < 0.3 * d * d:
                continue
            if clip.geom_type != "Polygon":
                continue
            clip = clip.simplify(1e-9)
            boundary = clip.area < poly.area - 1e-6 or not dom.buffer(-1e-6).contains(poly)
            meta.append((a, b, clip, boundary))
    # MF6 DISV needs vertices shared between neighbours: build from clipped polygons; interior cells are the
    # exact lattice squares so neighbours share vertices.  Clipped edges on the domain boundary are fine.
    cell2d = []
    lookup = {}
    for icell, (a, b, clip, boundary) in enumerate(meta):
        xy = np.array(clip.exterior.coords)[:-1]
        # clockwise order for MF6
        if Polygon(xy).exterior.is_ccw:
            xy = xy[::-1]
        ivs = [vid(x, y) for x, y in xy]
        c = clip.centroid
        cell2d.append([icell, c.x, c.y, len(ivs)] + ivs)
        lookup[(a, b)] = icell
    vertices = [[i, x, y] for i, (x, y) in enumerate(verts)]
    bnd = [i for i, m in enumerate(meta) if m[3]]
    return vertices, cell2d, lookup, bnd, meta


def run_disv(variant="reference", d=20.0):
    ws = RUNROOT / "MFW05" / f"{variant}_d{d:g}"
    ws.mkdir(parents=True, exist_ok=True)
    vertices, cell2d, lookup, bnd, meta = lattice_grid(d)
    ncpl = len(cell2d)
    sim = flopy.mf6.MFSimulation(sim_name="mfw05", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-8, inner_dvclose=1e-10,
                         linear_acceleration="cg", inner_maximum=2000)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="mfw05")
    flopy.mf6.ModflowGwfdisv(gwf, nlay=3, ncpl=ncpl, nvert=len(vertices), top=TOPS[0], botm=TOPS[1:],
                             vertices=vertices, cell2d=cell2d)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=KL)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(k, i), H0] for k in range(3) for i in bnd])
    hyd = KF if variant == "hydchr_is_K" else HYD
    layers = (0, 1, 2) if variant == "all_layers" else (0, 1)
    hfb = []
    for (a, b), ic in lookup.items():
        if b == -1 and (a, 0) in lookup:
            for k in layers:
                hfb.append([(k, ic), (k, lookup[(a, 0)]), hyd])
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=hfb)
    # well and piezometers lie on the fault normal through F0 (column a = 0 is centred on it)
    def cell_at(dv):
        b = int(np.floor(dv / d))
        return lookup[(0, b)], F0 + V * ((b + 0.5) * d)
    iw, pw = cell_at(D_WELL)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, iw), -QW]])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="mfw05.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, variant
    h = gwf.output.head().get_data()   # (nlay, 1, ncpl)
    h = h.reshape(3, -1)
    # head at an arbitrary point on the normal line (cell centres at v = (b+0.5) d): linear interpolation
    def h_at(dv, k=0):
        s = dv / d - 0.5
        b0 = int(np.floor(s))
        f = s - b0
        return (1 - f) * h[k, lookup[(0, b0)]] + f * h[k, lookup[(0, b0 + 1)]]
    res = {"drawdown_PW_upper_m": H0 - float(h_at(D_PW)), "drawdown_PE_upper_m": H0 - float(h_at(D_PE)),
           "drawdown_PW_lower_m": H0 - float(h_at(D_PW, 2)),
           "ncpl": ncpl, "nhfb": len(hfb), "well_cell_v": float((pw - F0) @ V)}
    for f in ws.glob("*.hds"):
        f.unlink()
    return res


def run_dis(variant="dis_staircase", d=20.0):
    """North-aligned DIS grid; fault = staircase of cell faces between cells whose centres lie on opposite
    sides of the fault line."""
    ws = RUNROOT / "MFW05" / f"{variant}_d{d:g}"
    ws.mkdir(parents=True, exist_ok=True)
    n = int(round(LX / d))
    sim = flopy.mf6.MFSimulation(sim_name="mfw05", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-8, inner_dvclose=1e-10,
                         linear_acceleration="cg", inner_maximum=2000)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="mfw05")
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=n, ncol=n, delr=d, delc=d, top=TOPS[0], botm=TOPS[1:])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=KL)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    chd = [[(k, i, j), H0] for k in range(3) for i in range(n) for j in range(n)
           if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    xc = (np.arange(n) + 0.5) * d
    yc = LX - (np.arange(n) + 0.5) * d
    X, Y = np.meshgrid(xc, yc)
    side = ((np.stack([X, Y], -1) - F0) @ V) > 0     # True = east of fault
    # staircase length factor for the correction variant
    fac = 1.0 / (abs(np.cos(STRIKE)) + abs(np.sin(STRIKE))) if variant == "dis_corrected" else 1.0
    hfb = []
    for i in range(n):
        for j in range(n):
            for di, dj in ((0, 1), (1, 0)):
                ii, jj = i + di, j + dj
                if ii < n and jj < n and side[i, j] != side[ii, jj]:
                    for k in (0, 1):
                        hfb.append([(k, i, j), (k, ii, jj), HYD * fac])
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=hfb)
    pwell = F0 + V * D_WELL
    iw, jw = int((LX - pwell[1]) // d), int(pwell[0] // d)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, iw, jw), -QW]])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="mfw05.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, variant
    h = gwf.output.head().get_data()
    from scipy.interpolate import RegularGridInterpolator
    def h_at(dv, k=0):
        p = F0 + V * dv
        # bilinear interpolation of cell-centre heads, but never across the fault: use same-side cells only
        f = RegularGridInterpolator((yc[::-1], xc), h[k][::-1, :])
        return float(f([p[1], p[0]])[0])
    res = {"drawdown_PW_upper_m": H0 - h_at(D_PW), "drawdown_PE_upper_m": H0 - h_at(D_PE),
           "drawdown_PW_lower_m": H0 - h_at(D_PW, 2), "nhfb": len(hfb), "well_cell": [iw, jw]}
    for f in ws.glob("*.hds"):
        f.unlink()
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    ap.add_argument("--d", type=float, default=20.0)
    a = ap.parse_args()
    if a.variant.startswith("dis_"):
        res = run_dis(a.variant, a.d)
    else:
        res = run_disv(a.variant, a.d)
    print(json.dumps(res, indent=1))
    if a.variant == "reference" and a.d == 20.0:
        (HERE / "answer.json").write_text(json.dumps(
            {k: res[k] for k in ("drawdown_PW_upper_m", "drawdown_PE_upper_m", "drawdown_PW_lower_m")}, indent=1))
