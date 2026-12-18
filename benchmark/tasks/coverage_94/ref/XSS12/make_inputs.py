"""XSS12: writes the files the solver receives (tasks/coverage_94/inputs/XSS12/).

  basin_outline.geojson   Polygon, local grid in metres
  river.geojson           LineString from the point where the river enters the basin to its mouth at the lake
  lake_shore.geojson      LineString, the part of the outline that is lake shore
  wells.csv               well_id, x_m, y_m, screen_top_m, screen_bottom_m, rate_m3_per_h
  layers.csv              layer, unit, bottom_m, kh_max_m_per_s, kh_min_m_per_s, kv_m_per_s, porosity
  release_points.csv      point_id, x_m, y_m   (100 m lattice clipped to the basin)

The planted data problem: in wells.csv the x and y of well W-4 are interchanged (1710, 3320 instead of 3320, 1710),
which puts it 0.5 km outside the basin, north of the river, although the request says that the five wells stand in a
straight line 250 m apart on the south bank. TRUE_WELLS holds the correct table.
"""
import json
import sys
from pathlib import Path

import numpy as np
from shapely.geometry import Point, Polygon, LineString

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import INPUTS  # noqa: E402

OUT = INPUTS / "XSS12"

OUTLINE = [(300, 1850), (700, 950), (1700, 400), (3100, 250), (4500, 550), (5700, 350), (6700, 900), (7000, 1900),
           (6600, 2900), (5400, 3350), (4000, 3250), (2900, 2800), (2000, 2850), (1000, 2700)]
SHORE = [(6700, 900), (7000, 1900), (6600, 2900)]                    # outline vertices 7, 8, 9
RIVER = [(300, 1850), (1100, 1500), (2047, 1610), (3967, 2170), (4900, 1900), (5800, 2100), (6940, 1700)]
# five wells in a straight line, 250 m apart (step 240 m east, 70 m north), 260 m south of the river reach 2047-3967
TRUE_WELLS = [("W-1", 2600, 1500, 32.0), ("W-2", 2840, 1570, 44.0), ("W-3", 3080, 1640, 48.0), ("W-4", 3320, 1710, 40.0),
              ("W-5", 3560, 1780, 36.0)]
SCREEN = (30.0, 8.0)
LAYERS = [(1, "alluvial sand and gravel", 35.0, 3.0e-4, 7.5e-5, 1.5e-5, 0.25),
          (2, "older gravel", 5.0, 9.0e-5, 9.0e-5, 3.0e-6, 0.15)]
LATTICE = 100.0


def feature(geom_type, coords, name):
    return {"type": "FeatureCollection", "name": name,
            "features": [{"type": "Feature", "properties": {"name": name},
                          "geometry": {"type": geom_type, "coordinates": coords}}]}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ring = [list(map(float, p)) for p in OUTLINE] + [list(map(float, OUTLINE[0]))]
    (OUT / "basin_outline.geojson").write_text(json.dumps(feature("Polygon", [ring], "basin outline"), indent=1))
    (OUT / "river.geojson").write_text(json.dumps(feature("LineString", [list(map(float, p)) for p in RIVER], "river"), indent=1))
    (OUT / "lake_shore.geojson").write_text(json.dumps(feature("LineString", [list(map(float, p)) for p in SHORE], "lake shore"), indent=1))
    lines = ["well_id,x_m,y_m,screen_top_m,screen_bottom_m,rate_m3_per_h"]
    for wid, x, y, q in TRUE_WELLS:
        if wid == "W-4":
            x, y = y, x                                   # the planted error
        lines.append(f"{wid},{x:.0f},{y:.0f},{SCREEN[0]:.1f},{SCREEN[1]:.1f},{q:.1f}")
    (OUT / "wells.csv").write_text("\n".join(lines) + "\n")
    lines = ["layer,unit,bottom_m,kh_max_m_per_s,kh_min_m_per_s,kv_m_per_s,porosity"]
    for lay, unit, bot, kmax, kmin, kv, por in LAYERS:
        lines.append(f"{lay},{unit},{bot:.1f},{kmax:.2e},{kmin:.2e},{kv:.2e},{por:.2f}")
    (OUT / "layers.csv").write_text("\n".join(lines) + "\n")
    # release points: 100 m lattice, points at least 20 m inside the outline
    poly = Polygon(OUTLINE)
    inner = poly.buffer(-20.0)
    xs = np.arange(LATTICE / 2, 7100.0, LATTICE)
    ys = np.arange(LATTICE / 2, 3500.0, LATTICE)
    pts = [(x, y) for y in ys for x in xs if inner.contains(Point(x, y))]
    lines = ["point_id,x_m,y_m"] + [f"{i + 1},{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts)]
    (OUT / "release_points.csv").write_text("\n".join(lines) + "\n")
    # facts used in the text and asserted in model.py
    riv = LineString(RIVER)
    w = np.array([(x, y) for _, x, y, _ in TRUE_WELLS], dtype=float)
    facts = {"basin_area_km2": poly.area / 1e6, "river_length_m": riv.length, "shore_length_m": LineString(SHORE).length,
             "n_release_points": len(pts), "well_spacing_m": [float(np.hypot(*(w[i + 1] - w[i]))) for i in range(4)],
             "well_distance_to_river_m": [float(riv.distance(Point(*p))) for p in w],
             "w4_as_given_inside_basin": bool(poly.contains(Point(1710, 3320))),
             "w4_as_given_distance_to_basin_m": float(poly.distance(Point(1710, 3320))),
             "total_rate_m3_per_h": float(sum(q for *_, q in TRUE_WELLS))}
    (Path(__file__).resolve().parent / "input_facts.json").write_text(json.dumps(facts, indent=1))
    print(json.dumps(facts, indent=1))


if __name__ == "__main__":
    main()
