"""Generate the input files for XSA04 (creek centerline GeoJSON and daily inflow record)."""
import json, os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "inputs", "XSA04")
os.makedirs(OUT, exist_ok=True)

# --- creek centerline: meandering line from the west edge (x=0) to the east edge (x=21000), local ft coords
xs = np.arange(0.0, 21000.0 + 1.0, 300.0)
ys = 5100.0 + 820.0 * np.sin(2 * np.pi * xs / 6300.0 + 0.05) + 100.0 * np.sin(2 * np.pi * xs / 2300.0)
coords = [[round(float(x), 1), round(float(y), 1)] for x, y in zip(xs, ys)]
gj = {"type": "FeatureCollection",
      "name": "cottonwood_creek_centerline",
      "crs_note": "local model coordinates in feet; origin = SW corner of the groundwater model",
      "features": [{"type": "Feature",
                    "properties": {"name": "Cottonwood Creek", "flow_direction": "first vertex is upstream (west edge)"},
                    "geometry": {"type": "LineString", "coordinates": coords}}]}
with open(os.path.join(OUT, "creek_centerline.geojson"), "w") as f:
    json.dump(gj, f, indent=1)

# --- daily mean inflow at the west model edge, 1 Apr - 29 Jul 2025 (120 days), cfs
rng = np.random.default_rng(20250401)
d = np.arange(120)
base = 14.0 + 56.0 * np.exp(-((d - 42.0) / 26.0) ** 2) + 20.0 * np.exp(-d / 30.0)
noise = rng.normal(0.0, 0.025, d.size)
q = base * (1.0 + noise)
dates = pd.date_range("2025-04-01", periods=120, freq="D")
df = pd.DataFrame({"date": dates.strftime("%Y-%m-%d"), "mean_flow_cfs": np.round(q, 2)})
df.to_csv(os.path.join(OUT, "cottonwood_inflow_2025.csv"), index=False)
print(df.head(), df.tail(), df.mean_flow_cfs.min(), df.mean_flow_cfs.max())
