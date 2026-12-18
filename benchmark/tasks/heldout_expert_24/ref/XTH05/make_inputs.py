"""Generate inputs of XTH05 (Mill Creek / Hollow Valley Foods infiltration basin), US customary units.

Writes tasks/heldout_expert_24/inputs/XTH05/:
  mill_creek_upstream_2026_2030.csv   month, flow_cfs, water_temp_F          (creek entering the study reach)
  hvf_basin_discharge_2026_2030.csv   month, discharge_gpm, discharge_temp_F (water released to the basin)
  site_features.geojson               creek centreline (LineString), basin footprint (Polygon), bank well (Point);
                                      local plant grid in feet, origin at the SW corner of the study area
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "inputs" / "XTH05"

FLOW = [34, 38, 52, 47, 33, 20, 13.5, 11.0, 12.5, 16, 24, 31]       # cfs
TEMP = [37.5, 38.5, 43, 50, 56.5, 62, 65.5, 64.5, 59.5, 52, 45, 39.5]  # degF
Q_GPM = [180, 180, 190, 200, 230, 250, 260, 260, 240, 210, 190, 180]
T_DIS = [68, 68, 70, 74, 80, 86, 90, 90, 85, 78, 72, 69]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(1953)
    r1 = ["month,flow_cfs,water_temp_F"]
    r2 = ["month,discharge_gpm,discharge_temp_F"]
    for y in range(2026, 2031):
        wet = rng.uniform(0.85, 1.15)
        for m in range(12):
            r1.append(f"{y}-{m + 1:02d},{FLOW[m] * wet * rng.uniform(0.95, 1.05):.1f},{TEMP[m] + rng.uniform(-0.6, 0.6):.1f}")
            grow = 1.0 + 0.03 * (y - 2026)
            r2.append(f"{y}-{m + 1:02d},{Q_GPM[m] * grow:.0f},{T_DIS[m] + rng.uniform(-0.8, 0.8):.1f}")
    (OUT / "mill_creek_upstream_2026_2030.csv").write_text("\n".join(r1) + "\n")
    (OUT / "hvf_basin_discharge_2026_2030.csv").write_text("\n".join(r2) + "\n")
    feats = [
        {"type": "Feature", "properties": {"kind": "creek_centreline", "id": "Mill Creek"},
         "geometry": {"type": "LineString", "coordinates": [[0.0, 1625.0], [4000.0, 1625.0]]}},
        {"type": "Feature", "properties": {"kind": "infiltration_basin", "id": "HVF basin 2"},
         "geometry": {"type": "Polygon", "coordinates": [[[1950.0, 1100.0], [2150.0, 1100.0], [2150.0, 1250.0],
                                                           [1950.0, 1250.0], [1950.0, 1100.0]]]}},
        {"type": "Feature", "properties": {"kind": "monitoring_well", "id": "BW-2", "screen_mid_elev_ft": 510.0},
         "geometry": {"type": "Point", "coordinates": [2075.0, 1525.0]}},
        {"type": "Feature", "properties": {"kind": "stream_gage", "id": "Mill Ck at property line"},
         "geometry": {"type": "Point", "coordinates": [4000.0, 1625.0]}},
    ]
    gj = {"type": "FeatureCollection", "name": "mill_creek_site",
          "crs": {"type": "name", "properties": {"name": "local plant grid, US survey feet, origin SW corner"}},
          "features": feats}
    (OUT / "site_features.geojson").write_text(json.dumps(gj, indent=1))
    print("\n".join(r1[:8])); print("\n".join(r2[:8]))


if __name__ == "__main__":
    main()
