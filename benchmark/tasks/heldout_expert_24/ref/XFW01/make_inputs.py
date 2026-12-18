"""Generate the input files of XFW01 (synthetic but realistic).  Run once; writes to tasks/heldout_expert_24/inputs/XFW01/.
The hidden data issue: the screen of monitoring well MW-2 is listed as DEPTHS below land surface (100-110 ft)
instead of elevations, while its unit column says Lower Sand (elevations 40 to -60 ft); land surface is 120 ft,
so the screen is at elevation 20 to 10 ft.  (Used as elevations, MW-2 would fall in the water-table unit.)"""
import os, csv, datetime as dt
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "inputs", "XFW01")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20240601)
start = dt.date(2024, 6, 1)
days = [start + dt.timedelta(days=i) for i in range(122)]          # Jun 1 .. Sep 30
q = []
for i, d in enumerate(days):
    doy = (d - start).days
    base = 430 + 260 * np.exp(-((doy - 70) / 38.0) ** 2)               # summer peak in mid-August
    v = base + rng.normal(0, 18)
    q.append(round(float(min(v, 745.0)), 1))
# maintenance outages (pump off all day)
for d in (dt.date(2024, 6, 18), dt.date(2024, 7, 23), dt.date(2024, 9, 10)):
    q[(d - start).days] = 0.0
# last week: steady high demand, pump at a near-constant rate
for k in range(7):
    q[-7 + k] = [655.0, 660.0, 650.0, 662.0, 668.0, 671.0, 675.0][k]
with open(os.path.join(OUT, "pw3_meter_2024.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["date", "pumping_gpm"])
    for d, v in zip(days, q):
        w.writerow([d.isoformat(), f"{v:.1f}"])
wells = [
    ["PW-3", 4050.0, 4050.0, "production (new)", "Upper Sand", 72.0, 60.0, 0.5],
    ["PW-3", 4050.0, 4050.0, "production (new)", "Lower Sand", 40.0, 10.0, 0.5],
    ["PW-1", 2550.0, 4850.0, "production (existing)", "Lower Sand", 40.0, -60.0, 0.5],
    ["MW-1", 4550.0, 4050.0, "monitoring", "Upper Sand", 70.0, 65.0, 0.083],
    ["MW-2", 4050.0, 5050.0, "monitoring", "Lower Sand", 100.0, 110.0, 0.083],   # hidden issue: depths bgs
]
with open(os.path.join(OUT, "wells.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["well_id", "x_ft", "y_ft", "type", "unit", "screen_top_elev_ft", "screen_bottom_elev_ft", "radius_ft"])
    for r in wells:
        w.writerow(r)
print("written to", os.path.abspath(OUT))
