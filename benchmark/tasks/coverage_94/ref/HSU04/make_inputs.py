"""HSU04 inputs: valley outline and tannery footprint (GeoJSON), river cells (CSV), 30 parameter sets (CSV).
Writes inputs/HSU04/. Fixed seed."""
import json
from pathlib import Path

import numpy as np
from shapely.geometry import Point, Polygon

OUT = Path(__file__).resolve().parents[2] / "inputs" / "HSU04"
NROW, NCOL, D = 40, 60, 50.0
VALLEY = [(123, 416), (646, 111), (1432, 55), (2212, 187), (2849, 104), (2926, 1006), (2767, 1797), (2013, 1924),
          (1179, 1816), (471, 1912), (98, 1312)]
TANNERY = [(1007, 1106), (1389, 1052), (1456, 1389), (1233, 1505), (1004, 1435)]
N = 30


def lhs(rng, n):
    return (rng.permutation(n) + rng.random(n)) / n


def active_mask():
    poly = Polygon(VALLEY)
    xc = (np.arange(NCOL) + 0.5) * D
    yc = NROW * D - (np.arange(NROW) + 0.5) * D
    act = np.zeros((NROW, NCOL), bool)
    dmin = 1e9
    for i in range(NROW):
        for j in range(NCOL):
            p = Point(xc[j], yc[i])
            act[i, j] = poly.contains(p)
            dmin = min(dmin, poly.exterior.distance(p))
    return act, dmin


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    feats = [{"type": "Feature", "properties": {"name": "valley_outline"},
              "geometry": {"type": "Polygon", "coordinates": [[list(map(float, p)) for p in VALLEY + VALLEY[:1]]]}},
             {"type": "Feature", "properties": {"name": "tannery_footprint"},
              "geometry": {"type": "Polygon", "coordinates": [[list(map(float, p)) for p in TANNERY + TANNERY[:1]]]}}]
    (OUT / "site.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": feats}, indent=1))
    act, dmin = active_mask()
    print("active cells", act.sum(), "min distance of a cell centre to the outline", round(dmin, 2))
    assert dmin > 1.0
    # river: easternmost active cell of rows 5 to 38 (the eastern edge of the valley); stage falls from north to south
    rows = [i for i in range(NROW) if act[i].any() and np.where(act[i])[0].max() + 1 >= 55]
    assert rows == list(range(4, 38))          # rows 5 to 38
    with open(OUT / "river_cells.csv", "w") as f:
        f.write("row,column,stage_m\n")
        for n_, i in enumerate(rows):
            j = int(np.where(act[i])[0].max())
            stage = 24.0 - 1.5 * n_ / (len(rows) - 1)
            f.write(f"{i + 1},{j + 1},{stage:.3f}\n")
    rng = np.random.default_rng(40404)
    u = np.column_stack([lhs(rng, N) for _ in range(4)])
    k1 = 10 ** (np.log10(6.0) + u[:, 0] * np.log10(30.0 / 6.0))
    k2 = 10 ** (np.log10(30.0) + u[:, 1] * np.log10(120.0 / 30.0))
    rch = 180.0 + u[:, 2] * 140.0
    criv = 10 ** (np.log10(50.0) + u[:, 3] * 1.0)
    with open(OUT / "parameter_sets.csv", "w") as f:
        f.write("set,K_sand_m_per_d,K_gravel_m_per_d,recharge_mm_per_yr,riverbed_conductance_m2_per_d\n")
        for i in range(N):
            f.write(f"{i + 1},{k1[i]:.2f},{k2[i]:.1f},{rch[i]:.0f},{criv[i]:.0f}\n")
    print(open(OUT / "river_cells.csv").read()[:120])
    print(open(OUT / "parameter_sets.csv").read()[:300])
