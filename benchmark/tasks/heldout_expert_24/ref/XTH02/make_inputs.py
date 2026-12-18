"""Generate the input files of XTH02 (Las Garzas tile-drain salinity).

Writes to tasks/heldout_expert_24/inputs/XTH02/:
  monthly_water_2026_2045.csv  month, irrigation_applied_mm, rainfall_mm, gw_et_max_mm_per_day
  canal_tds_2026_2045.csv      month, canal_TDS_mg_L   <-- planted issue: values are g/L (0.3-0.6)
  field_features.geojson       tile-drained area (Polygon), canal (LineString), monitoring well (Point)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "inputs" / "XTH02"

IRR = [0, 0, 30, 90, 140, 170, 180, 160, 100, 40, 0, 0]          # mm/month, typical
RAIN = [60, 55, 45, 20, 8, 2, 0, 0, 4, 15, 35, 55]                 # mm/month, typical
ETM = [0.3, 0.4, 0.7, 1.0, 1.4, 1.7, 1.8, 1.6, 1.2, 0.8, 0.4, 0.3]  # mm/d
TDS = [470, 480, 450, 420, 390, 370, 380, 410, 440, 470, 490, 480]  # mg/L canal


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20260101)
    years = list(range(2026, 2046))
    wet = rng.uniform(0.55, 1.55, len(years))           # rainfall factor per year
    rows_w, rows_c = [], []
    for iy, y in enumerate(years):
        irr_f = 1.0 + 0.12 * (1.0 - wet[iy])               # dry years -> more irrigation
        for m in range(12):
            irr = round(IRR[m] * irr_f * rng.uniform(0.93, 1.07), 1) if IRR[m] > 0 else 0.0
            rain = round(RAIN[m] * wet[iy] * rng.uniform(0.7, 1.3), 1) if RAIN[m] > 0 else 0.0
            et = round(ETM[m] * rng.uniform(0.95, 1.05), 2)
            tds = TDS[m] * rng.uniform(0.95, 1.05) * (1.0 + 0.004 * iy)   # slow upward trend
            rows_w.append(f"{y}-{m + 1:02d},{irr:.1f},{rain:.1f},{et:.2f}")
            rows_c.append(f"{y}-{m + 1:02d},{tds / 1000.0:.3f}")    # g/L written under a mg/L label
    (OUT / "monthly_water_2026_2045.csv").write_text(
        "month,irrigation_applied_mm,rainfall_mm,gw_et_max_mm_per_day\n" + "\n".join(rows_w) + "\n")
    (OUT / "canal_tds_2026_2045.csv").write_text("month,canal_TDS_mg_L\n" + "\n".join(rows_c) + "\n")

    feats = []
    # tile-drained fields (laterals 15 m apart, 1.8 m deep): one polygon, vertices on the 50 m grid lines
    poly = [[100.0, 50.0], [1900.0, 50.0], [1900.0, 800.0], [1300.0, 800.0], [1300.0, 1050.0], [100.0, 1050.0],
            [100.0, 50.0]]
    feats.append({"type": "Feature",
                  "properties": {"kind": "tile_drained_area", "id": "TD-7", "drain_elev_m": 98.2},
                  "geometry": {"type": "Polygon", "coordinates": [poly]}})
    feats.append({"type": "Feature", "properties": {"kind": "canal", "id": "Main Canal"},
                  "geometry": {"type": "LineString", "coordinates": [[0.0, 1175.0], [2000.0, 1175.0]]}})
    wells = {"MW-3": (1375.0, 575.0, 67.5)}
    for wid, (x, y, z) in wells.items():
        feats.append({"type": "Feature", "properties": {"kind": "monitoring_well", "id": wid, "screen_mid_elev_m": z},
                      "geometry": {"type": "Point", "coordinates": [x, y]}})
    gj = {"type": "FeatureCollection",
          "name": "las_garzas_block_7",
          "crs": {"type": "name", "properties": {"name": "local engineering grid, metres; origin = SW corner of block"}},
          "features": feats}
    (OUT / "field_features.geojson").write_text(json.dumps(gj, indent=1))
    print("wrote", sorted(p.name for p in OUT.iterdir()))


if __name__ == "__main__":
    main()
