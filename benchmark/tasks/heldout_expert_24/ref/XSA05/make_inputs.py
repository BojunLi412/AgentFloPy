"""Generate XSA05 inputs: pasture DEM (ESRI ASCII grid, ft) and 5-minute design-storm hyetograph (inches)."""
import os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XSA05"))
os.makedirs(OUT, exist_ok=True)

ncol, nrow, cs = 30, 20, 20.0
xc = (np.arange(ncol) + 0.5) * cs                 # cell-centre x, ft
yc = (nrow - np.arange(nrow) - 0.5) * cs          # cell-centre y (row 1 = north), ft
X, Y = np.meshgrid(xc, yc)
# plane falling 2.5 % to the south, V-shaped swale toward x = 300 ft (cross slope 1.5 %), small undulation
Z = 812.0 + 0.025 * Y + 0.015 * np.abs(X - 300.0) + 0.15 * np.sin(X / 47.0) * np.cos(Y / 61.0)
Z = np.round(Z, 2)
with open(os.path.join(OUT, "pasture_dem.asc"), "w") as f:
    f.write(f"ncols {ncol}\nnrows {nrow}\nxllcorner 0.0\nyllcorner 0.0\ncellsize {cs}\nNODATA_value -9999\n")
    for i in range(nrow):
        f.write(" ".join(f"{v:.2f}" for v in Z[i]) + "\n")

# 2-hour design storm, 5-min increments (SCS type-II-like shape), total 2.43 in
t = np.arange(5, 125, 5)                            # interval end, minutes
w = np.array([1, 1, 1.2, 1.3, 1.5, 1.8, 2.2, 3.0, 4.2, 7.0, 16.0, 30.0, 12.0, 6.0, 4.0, 3.0, 2.4, 2.0, 1.7, 1.5, 1.3, 1.2, 1.1, 1.0])
d = w / w.sum() * 2.43
d = np.round(d, 3)
d[-1] += round(2.43 - d.sum(), 3)
assert abs(d.sum() - 2.43) < 1e-9, d.sum()
rows = [(int(ti), float(di)) for ti, di in zip(t, d)]
# hidden issue: the 10-min..15-min? no -> the interval ending at 65 min was keyed in millimetres
k = list(t).index(65)
true_val = rows[k][1]
rows[k] = (rows[k][0], round(true_val * 25.4, 2))
with open(os.path.join(OUT, "design_storm_5min.csv"), "w") as f:
    f.write("interval_end_min,depth_in\n")
    for ti, di in rows:
        f.write(f"{ti},{di:.3f}\n" if ti != 65 else f"{ti},{di:.2f}\n")
print("true depths:", d, "sum", d.sum(), "planted mm value at 65 min:", rows[k], "true", true_val)
print("DEM range", Z.min(), Z.max())
