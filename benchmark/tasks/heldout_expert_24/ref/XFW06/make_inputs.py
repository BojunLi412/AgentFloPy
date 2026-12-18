"""Generate XFW06 inputs: Voronoi DISV grid whose cell edges follow the fault/wall trace, the fault and wall
traces (GeoJSON), observation wells with measured depth to water (hidden issue: MW-11 measuring-point elevation
reported in metres), well-field coordinates.  The 'observed' heads come from the true model (K_fault = 0.020 ft/d)
plus measurement noise."""
import os, sys, json, csv
import numpy as np
from scipy.spatial import Voronoi
from shapely.geometry import Polygon, box
from shapely.geometry.polygon import orient

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "inputs", "XFW06")
os.makedirs(OUT, exist_ok=True)
LX, LY = 12000.0, 10000.0
A = np.array([3600.0, 10000.0])           # fault, north end (on the north boundary)
B = np.array([6600.0, 3000.0])            # fault south tip = start of the planned wall
U = (B - A) / np.linalg.norm(B - A)
NRM = np.array([-U[1], U[0]])             # unit normal
T_END = (A[1] - 0.0) / -U[1]              # line reaches y = 0
C = A + U * (A[1] - 1000.0) / -U[1]       # wall south end at y = 1000
D = A + U * T_END                         # line meets the south boundary (no barrier south of C)


OBS_WELLS = [  # id, x, y, layer  (each monitoring well is a Voronoi generator = cell centre)
    ("MW-1", 1200.0, 8600.0, 1), ("MW-2", 2600.0, 4300.0, 2), ("MW-3", 3300.0, 7500.0, 1),
    ("MW-4", 3700.0, 8100.0, 2), ("MW-5", 4900.0, 5600.0, 1), ("MW-6", 5400.0, 3600.0, 2),
    ("MW-7", 5000.0, 8600.0, 1), ("MW-8", 5900.0, 6400.0, 2), ("MW-9", 6900.0, 4300.0, 1),
    ("MW-10", 7600.0, 8800.0, 2), ("MW-11", 6300.0, 7300.0, 1), ("MW-12", 9400.0, 6200.0, 2),
    ("MW-13", 10500.0, 3000.0, 1), ("MW-14", 3800.0, 1800.0, 2)]
PUMP_WELLS = [(8000.0, 7000.0), (8400.0, 5500.0), (8800.0, 4000.0), (7600.0, 2200.0), (8200.0, 1600.0)]


def build_points(scale=1.0):
    pts = []
    fixed = [np.array([x, y]) for _, x, y, _ in OBS_WELLS] + [np.array(p) for p in PUMP_WELLS]
    s = np.linalg.norm(B - A) / (28.0 * scale)      # B (fault tip), C (wall end) and D fall exactly on cell edges
    dlt = s / 2.0
    t = s / 2.0
    while t < T_END:
        p = A + U * t
        pts.append(p + NRM * dlt)
        pts.append(p - NRM * dlt)
        t += s
    # hexagonal background lattice, 420 ft spacing, away from the line
    h = 420.0 / scale
    yy = 0.5 * h * np.sqrt(3) / 2
    row = 0
    while yy < LY:
        xx = (0.25 * h) if row % 2 == 0 else (0.75 * h)
        while xx < LX:
            q = np.array([xx, yy])
            dist = abs(np.dot(q - A, NRM))
            if dist > 330.0 / scale and min(np.linalg.norm(q - f) for f in fixed) > 0.55 * h:
                pts.append(q)
            xx += h
        yy += h * np.sqrt(3) / 2
        row += 1
    pts.extend(fixed)
    return np.array(pts)


def voronoi_cells(pts):
    refl = [pts]
    for ax, val in ((0, 0.0), (0, LX), (1, 0.0), (1, LY)):
        r = pts.copy()
        r[:, ax] = 2 * val - r[:, ax]
        refl.append(r)
    allp = np.vstack(refl)
    vor = Voronoi(allp)
    dom = box(0.0, 0.0, LX, LY)
    cells = []
    for i in range(len(pts)):
        reg = vor.regions[vor.point_region[i]]
        assert -1 not in reg and len(reg) > 2
        poly = Polygon(vor.vertices[reg]).intersection(dom)
        poly = orient(poly, sign=-1.0)               # clockwise
        cells.append(poly)
    return cells


def to_disv(pts, cells, tol=1e-3):
    verts, key2id, cell2d = [], {}, []
    for ic, poly in enumerate(cells):
        ids = []
        for x, y in list(poly.exterior.coords)[:-1]:
            k = (round(x / tol), round(y / tol))
            if k not in key2id:
                key2id[k] = len(verts)
                verts.append([len(verts), round(x, 4), round(y, 4)])
            if not ids or ids[-1] != key2id[k]:
                ids.append(key2id[k])
        if ids[0] == ids[-1]:
            ids = ids[:-1]
        cell2d.append([ic, round(float(pts[ic][0]), 4), round(float(pts[ic][1]), 4), len(ids)] + ids)
    return verts, cell2d


if __name__ == "__main__":
    pts = build_points()
    cells = voronoi_cells(pts)
    verts, cell2d = to_disv(pts, cells)
    areas = np.array([c.area for c in cells])
    assert abs(areas.sum() - LX * LY) < 1.0, areas.sum()
    grid = {"description": "Voronoi DISV grid for the Granite Wash basin model (feet, local frame, lower-left (0,0)). "
                           "cell2d rows: [icell2d, xc, yc, ncvert, iv1, iv2, ...] with vertices listed clockwise; "
                           "xc, yc are the Voronoi generator points (use them as the cell centres).",
            "nvert": len(verts), "ncpl": len(cell2d), "vertices": verts, "cell2d": cell2d}
    json.dump(grid, open(os.path.join(OUT, "grid_voronoi.json"), "w"))
    gj = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"name": "Granite Wash fault", "kind": "existing fault"},
         "geometry": {"type": "LineString", "coordinates": [A.round(3).tolist(), B.round(3).tolist()]}},
        {"type": "Feature", "properties": {"name": "planned grout curtain", "kind": "cutoff wall"},
         "geometry": {"type": "LineString", "coordinates": [B.round(3).tolist(), C.round(3).tolist()]}}]}
    json.dump(gj, open(os.path.join(OUT, "fault_and_wall.geojson"), "w"), indent=1)
    print("cells", len(cell2d), "vertices", len(verts), "min/max area", areas.min().round(0), areas.max().round(0),
          "C", C.round(2), "D", D.round(2))


# ---------------------------------------------------------------- observation wells (needs the grid above)
def make_obs(k_true=0.020, sigma=0.25, seed=7):
    sys.path.insert(0, HERE)
    import model
    wells = OBS_WELLS
    h, info = model.run_ss_heads(os.path.join(HERE, "scratch", "truth"), k_true, {})
    rng = np.random.default_rng(seed)
    rows = []
    for wid, x, y, lay in wells:
        c = model.cell_of(info["polys"], info["g"], x, y)
        head = float(h[lay - 1, 0, c]) + rng.normal(0.0, sigma)
        mp = round(1230.0 - 0.004 * x + 2.0, 2)            # 2-ft stick-up above land surface
        dtw = round(mp - head, 2)
        mp_rep = round(mp / 3.28084, 2) if wid == "MW-11" else mp     # hidden issue: metres
        rows.append([wid, x, y, lay, mp_rep, dtw])
    with open(os.path.join(OUT, "observation_wells.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["well_id", "x_ft", "y_ft", "layer", "mp_elev_ft", "dtw_ft"])
        w.writerows(rows)
    return rows


if __name__ == "__main__":
    for r in make_obs():
        print(r)
