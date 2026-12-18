"""Generate the XPS01 input files (pumping record, wells table, source-water area polygon).
Deterministic; writes to tasks/heldout_expert_24/inputs/XPS01/."""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "inputs", "XPS01")


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(20150101)
    months = pd.date_range("2015-01-01", "2024-12-01", freq="MS")
    m = months.month.values
    yr = months.year.values - 2015
    # PW-1: municipal supply, summer peak, slow growth
    pw1 = 430.0 * (1 + 0.025 * yr) * (1 + 0.22 * np.cos(2 * np.pi * (m - 7) / 12.0))
    pw1 = pw1 + rng.normal(0, 12.0, len(m))
    # PW-2: irrigation-season well (Apr-Sep high, low otherwise)
    pw2 = np.where((m >= 4) & (m <= 9), 200.0, 40.0) * (1 + 0.015 * yr) + rng.normal(0, 8.0, len(m))
    df = pd.DataFrame({"month": months.strftime("%Y-%m"),
                       "PW1_gpm": np.round(pw1, 0).astype(int),
                       "PW2_gpm": np.round(pw2, 0).astype(int)})
    df.to_csv(os.path.join(OUT, "pumping_record.csv"), index=False)

    wells = pd.DataFrame({
        "well": ["PW-1", "PW-2"],
        "x_m": [1530.0, 2040.0],
        "y_m": [980.0, 1620.0],
        "screen_top_m": [72.0, 86.0],
        "screen_bottom_m": [58.0, 81.0],
        "pumping_2014_avg_gpm": [420, 110],
    })
    wells.to_csv(os.path.join(OUT, "wells.csv"), index=False)

    poly = [[600.0, 300.0], [1750.0, 260.0], [2250.0, 650.0], [2380.0, 1500.0], [1650.0, 1830.0],
            [700.0, 1700.0], [420.0, 1050.0], [600.0, 300.0]]
    gj = {"type": "FeatureCollection",
          "name": "source_water_area",
          "crs_note": "site coordinates in metres; origin at the south-west corner of the model domain",
          "features": [{"type": "Feature", "properties": {"name": "SWAA"},
                        "geometry": {"type": "Polygon", "coordinates": [poly]}}]}
    with open(os.path.join(OUT, "source_area.geojson"), "w") as f:
        json.dump(gj, f, indent=1)
    print(df.head(), "\n", wells)


if __name__ == "__main__":
    main()
