"""Generate the XFW02 input files: land-surface array, SFR reach table and the surveyed channel cross-section.
Grid: 40 rows x 60 columns of 250-ft cells; local frame, lower-left corner (0, 0), row 1 = north edge.
The creek centreline yc(x) = 5125 + 900 sin(2 pi x / 7500) is intersected exactly with the grid."""
import os, csv, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "inputs", "XFW02")
os.makedirs(OUT, exist_ok=True)
NR, NC, D = 40, 60, 250.0


def yc(x):
    return 5125.0 + 900.0 * np.sin(2 * np.pi * x / 7500.0)


def top_fn(x, y):
    return 320.0 - 0.0025 * x + 0.008 * np.abs(y - yc(x))


# land surface at cell centres
xc = (np.arange(NC) + 0.5) * D
ycen = 10000.0 - (np.arange(NR) + 0.5) * D
X, Y = np.meshgrid(xc, ycen)
top = np.round(top_fn(X, Y), 2)
np.savetxt(os.path.join(OUT, "land_surface_ft.txt"), top, fmt="%.2f")

# exact intersection of the densely sampled centreline with the grid -> reaches (cell, length)
xs = np.linspace(0.0, 15000.0, 300001)
ys = yc(xs)
col = np.minimum((xs // D).astype(int), NC - 1)
row = np.minimum(((10000.0 - ys) // D).astype(int), NR - 1)
seg = np.hypot(np.diff(xs), np.diff(ys))
key = list(zip(row[:-1], col[:-1]))
reaches, s_cum = [], 0.0
cur, L, s0 = key[0], 0.0, 0.0
for k, (rc, l) in enumerate(zip(key, seg)):
    if rc != cur:
        reaches.append((cur, L, s0))
        s0 += L
        cur, L = rc, 0.0
    L += l
reaches.append((cur, L, s0))
total = sum(r[1] for r in reaches)
rows = []
for i, ((r, c), L, s0) in enumerate(reaches):
    smid = s0 + 0.5 * L
    rtp = 315.0 - 0.0021 * smid            # streambed top (lowest point of the channel) along the creek
    rows.append([i + 1, r + 1, c + 1, round(L, 2), round(rtp, 3), 0.0021])
with open(os.path.join(OUT, "willow_creek_reaches.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["reach", "row", "col", "length_ft", "streambed_top_ft", "slope"])
    w.writerows(rows)
# surveyed cross-section (station from left bank, bed elevation relative to the thalweg)
xs_pts = [(0.0, 4.6), (5.0, 2.9), (9.0, 1.4), (13.0, 0.4), (17.0, 0.0), (21.0, 0.3), (26.0, 1.5), (31.0, 3.1), (36.0, 4.7)]
with open(os.path.join(OUT, "channel_cross_section.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["station_ft", "elevation_above_thalweg_ft"])
    w.writerows(xs_pts)
print(len(rows), "reaches, total length", round(total, 1), "ft; top range", top.min(), top.max())
