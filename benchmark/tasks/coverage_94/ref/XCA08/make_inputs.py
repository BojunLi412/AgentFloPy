"""XCA08: write the GeoJSON outlines, the wells, and the observations (hidden true model + noise).
python make_inputs.py"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402

TRUE = [35.0, 10.0, 1.12]        # K alluvium (m/d), Kmax sandstone (m/d), recharge factor -- hidden
SEED = 5801
BASIN = [(630, 1540), (2470, 530), (5530, 340), (8470, 730), (11170, 1830), (11560, 4530), (10770, 7330), (8230, 8570),
         (5030, 8670), (2230, 7970), (530, 5970), (330, 3530)]
ALLUVIUM = [(1030, 1930), (2630, 1530), (4230, 2730), (6230, 4030), (8230, 5630), (10170, 6930), (9730, 7670),
            (7970, 7330), (5970, 5930), (3970, 4530), (2430, 3530), (930, 3330)]
LAKE = [(1130, 2130), (2330, 1930), (2730, 2730), (1930, 3170), (1130, 2970)]
RIVER_LINE = [(9500, 7250), (8100, 6450), (6100, 4950), (4100, 3600), (2760, 2900)]   # valley axis, upstream to the lake
RIVER_STAGE_UP, RIVER_STAGE_DOWN, RIVER_COND = 121.0, 112.4, 800.0
WELLS = [("PW-A", 7500, 2700, "sandstone", 18.0), ("PW-B", 3300, 6700, "sandstone", 12.0),
         ("PW-C", 6100, 4700, "alluvium", 10.0)]
OBS = [("S-01", 1500, 5100, "sandstone", 0.20), ("S-02", 3100, 7500, "sandstone", 0.20),
       ("S-03", 5300, 7900, "sandstone", 0.20), ("S-04", 8300, 7900, "sandstone", 0.20),
       ("S-05", 10500, 5100, "sandstone", 0.20), ("S-06", 9900, 2900, "sandstone", 0.20),
       ("S-07", 7100, 6900, "sandstone", 0.20), ("S-08", 5100, 1500, "sandstone", 0.20),
       ("S-09", 3100, 1100, "sandstone", 0.20), ("S-10", 7300, 1100, "sandstone", 0.20),
       ("S-11", 3900, 5900, "sandstone", 0.20), ("S-12", 6300, 2700, "sandstone", 0.20),
       ("A-01", 2900, 3100, "alluvium", 0.10), ("A-02", 4300, 3700, "alluvium", 0.10),
       ("A-03", 5500, 4700, "alluvium", 0.10), ("A-04", 7100, 5700, "alluvium", 0.10),
       ("A-05", 8700, 6700, "alluvium", 0.10), ("A-06", 9500, 7100, "alluvium", 0.10)]


def main():
    M.INP.mkdir(parents=True, exist_ok=True)
    feats = [{"type": "Feature", "properties": {"name": n},
              "geometry": {"type": "Polygon", "coordinates": [[list(map(float, p)) for p in pts + [pts[0]]]]}}
             for n, pts in (("basin", BASIN), ("alluvium", ALLUVIUM), ("lake", LAKE))]
    (M.INP / "basin.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": feats}, indent=1))
    with open(M.INP / "wells.csv", "w") as f:
        f.write("well,x_m,y_m,unit,rate_L_per_s\n")
        f.writelines(f"{n},{x},{y},{u},{q:g}\n" for n, x, y, u, q in WELLS)
    with open(M.INP / "heads.csv", "w") as f:           # placeholder for the truth run
        f.write("well,x_m,y_m,unit,head_m,sd_m\n")
        f.writelines(f"{n},{x},{y},{u},0,{sd:.2f}\n" for n, x, y, u, sd in OBS)
    with open(M.INP / "springs.csv", "w") as f:
        f.write("spring,discharge_L_per_s\nKettle-1,0\nKettle-2,0\n")
    pol = M.polygons()
    b, a, lk = (M.inside(pol[n]) for n in ("basin", "alluvium", "lake"))
    # river cells along the valley axis (alluvium cells, not under the lake), stage falling linearly along the line
    pts = np.array(RIVER_LINE, float)
    seg = np.hypot(*np.diff(pts, axis=0).T)
    dist = np.concatenate([[0.0], np.cumsum(seg)])
    cells, sdist = [], []
    for d in np.arange(0.0, dist[-1], 20.0):
        k = min(np.searchsorted(dist, d, side="right") - 1, len(seg) - 1)
        x, y = pts[k] + (pts[k + 1] - pts[k]) * (d - dist[k]) / seg[k]
        rc = M.cell_of(x, y)
        if rc not in cells and a[rc] and not lk[rc]:
            cells.append(rc)
            sdist.append(d)
    with open(M.INP / "river_cells.csv", "w") as f:
        f.write("row,column,stage_m,conductance_m2_per_d\n")
        for (r, c), d in zip(cells, sdist):
            st = RIVER_STAGE_UP + (RIVER_STAGE_DOWN - RIVER_STAGE_UP) * d / dist[-1]
            f.write(f"{r + 1},{c + 1},{st:.2f},{RIVER_COND:g}\n")
    print("river cells", len(cells))
    print("active cells: basin", int(b.sum()), "alluvium", int(a.sum()), "lake", int(lk.sum()),
          "alluvium outside basin", int((a & ~b).sum()), "lake outside alluvium", int((lk & ~a).sum()))
    # no cell centre closer than 1 m to an outline (the inside test is then unambiguous)
    from shapely.geometry import LineString, Point
    X, Y = M.centres()
    for n in ("basin", "alluvium", "lake"):
        ring = LineString(pol[n])
        dmin = min(ring.distance(Point(x, y)) for x, y in zip(X.ravel(), Y.ravel()))
        print(n, "smallest distance of a cell centre to the outline (m):", round(dmin, 2))
    M.N_BASIN, M.N_ALLUVIUM, M.N_LAKE = int(b.sum()), int(a.sum()), int(lk.sum())
    for n, x, y, u, *_ in WELLS + OBS:
        r, c = M.cell_of(x, y)
        assert b[r, c] and (a[r, c] == (u == "alluvium")), (n, u, bool(a[r, c]), bool(b[r, c]))
    for n, (x, y, z) in M.SPRINGS.items():
        r, c = M.cell_of(x, y)
        assert b[r, c] and not a[r, c], n
    r, c = M.cell_of(*M.NEW_WELL)
    assert b[r, c] and not a[r, c]
    s = M.forward(TRUE, tag="truth")
    rng = np.random.default_rng(SEED)
    with open(M.INP / "heads.csv", "w") as f:
        f.write("well,x_m,y_m,unit,head_m,sd_m\n")
        for (n, x, y, u, sd), h in zip(OBS, s["h"]):
            f.write(f"{n},{x},{y},{u},{h + rng.normal(0, sd):.2f},{sd:.2f}\n")
    # the two springs were gauged separately; the model's two drains are compared as their sum
    import flopy
    ws = M.workspace("truth", HERE)
    q = flopy.utils.CellBudgetFile(ws / "m.cbc", precision="double").get_data(text="DRN")[0]["q"]
    tot = s["spring"] + rng.normal(0, 2.0)
    share = (-q / M.LPS) / s["spring"]
    with open(M.INP / "springs.csv", "w") as f:
        f.write("spring,discharge_L_per_s\n")
        f.write(f"Kettle-1,{tot * share[0]:.1f}\nKettle-2,{tot * share[1]:.1f}\n")
    print("true heads", np.round(s["h"], 2))
    print("true spring total", round(s["spring"], 2), "individual", np.round(-q / M.LPS, 2))
    dry = M.forward([TRUE[0], TRUE[1], TRUE[2]], tag="truth", drought=True)
    print("true spring in drought", round(dry["spring"], 2))
    for qn in (0, 20, 40):
        print("q_new", qn, "spring", round(M.forward(TRUE, tag="truth", q_new=qn)["spring"], 2))


if __name__ == "__main__":
    main()
