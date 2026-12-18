"""Generate XFW03 inputs: Loon Lake bathymetry grid and the 2025 monthly climate record.
Grid: 40 x 40 cells of 250 ft (local frame, lower-left corner (0,0), row 1 = north edge)."""
import os, csv
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "inputs", "XFW03")
os.makedirs(OUT, exist_ok=True)
N, D = 40, 250.0
xc = (np.arange(N) + 0.5) * D
yc = 10000.0 - (np.arange(N) + 0.5) * D
X, Y = np.meshgrid(xc, yc)
# kettle lake: ellipse centred at (4600, 5100), semi-axes 1,150 ft (x) and 850 ft (y)
r = np.sqrt(((X - 4600.0) / 1150.0) ** 2 + ((Y - 5100.0) / 850.0) ** 2)
lake = r <= 1.0
bottom = np.where(lake, np.round(1040.0 - 14.0 * (1.0 - r ** 2), 1), np.nan)
with open(os.path.join(OUT, "lake_bottom_ft.txt"), "w") as f:
    f.write("# Loon Lake bottom elevation (ft) for every model cell (row 1 = north); NaN = not lake\n")
    for i in range(N):
        f.write(" ".join("NaN" if np.isnan(v) else f"{v:.1f}" for v in bottom[i]) + "\n")
months = ["2025-04", "2025-05", "2025-06", "2025-07", "2025-08", "2025-09", "2025-10"]
precip = [2.9, 2.1, 1.4, 0.9, 0.6, 1.1, 1.8]          # in/month (dry year)
pan = [3.6, 5.2, 6.6, 7.4, 6.5, 4.6, 2.9]             # class-A pan evaporation, in/month
inflow = [4.0, 2.6, 1.3, 0.45, 0.15, 0.25, 1.6]       # Loon Creek inflow to the lake, monthly mean cfs
with open(os.path.join(OUT, "climate_2025.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["month", "precipitation_in", "pan_evaporation_in", "loon_creek_inflow_cfs"])
    for m, p, e, q in zip(months, precip, pan, inflow):
        w.writerow([m, p, e, q])
print("lake cells:", int(lake.sum()), "min bottom", np.nanmin(bottom))
