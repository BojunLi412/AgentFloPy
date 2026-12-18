"""Generate the input files of XTH01 (Calloway Works TCE pump-and-treat, dual-domain aquifer).

Writes to tasks/heldout_expert_24/inputs/XTH01/:
  tce_mobile_dec2025_ugL.txt   80 columns x 50 rows of TCE (ug/L) in the mobile (sand) domain, row 1 = north
  extraction_wells.csv         well, x_m, y_m
  extraction_schedule.csv      start_date, end_date, EW-1_gpm, EW-2_gpm
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "inputs" / "XTH01"
NX, NY, D = 80, 50, 10.0


def plume():
    x = (np.arange(NX) + 0.5) * D
    y = 500.0 - (np.arange(NY) + 0.5) * D          # row 1 = north
    X, Y = np.meshgrid(x, y)
    # skewed elongated plume: source near x=170, y=255; tail to the east with spreading
    s = np.clip(X - 120.0, 0.0, None)
    sig_y = 15.0 + 0.09 * s
    yc = 255.0 - 0.04 * s
    along = np.exp(-((X - 250.0) / 200.0) ** 2) * (X > 60.0)
    c = 2300.0 * along * np.exp(-0.5 * ((Y - yc) / sig_y) ** 2) * np.sqrt(15.0 / sig_y)
    rng = np.random.default_rng(7)
    c *= rng.uniform(0.9, 1.1, c.shape)
    c[c < 1.0] = 0.0
    return np.round(c, 0)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    c = plume()
    lines = ["# TCE in the mobile (sand) domain, ug/L, kriged to the 10 m model grid, December 2025",
             "# 50 rows (row 1 = northernmost, y = 500-490 m) x 80 columns (column 1 = westernmost, x = 0-10 m)"]
    lines += [" ".join(f"{v:.0f}" for v in row) for row in c]
    (OUT / "tce_mobile_dec2025_ugL.txt").write_text("\n".join(lines) + "\n")
    (OUT / "extraction_wells.csv").write_text("well,x_m,y_m\nEW-1,305.0,255.0\nEW-2,555.0,235.0\n")
    sched = ["start_date,end_date,EW-1_gpm,EW-2_gpm",
             "2026-01-01,2026-07-31,40,15",
             "2026-08-01,2026-08-31,40,0",
             "2026-09-01,2027-06-30,40,15",
             "2027-07-01,2035-12-31,30,20"]
    (OUT / "extraction_schedule.csv").write_text("\n".join(sched) + "\n")
    print("max", c.max(), "nonzero cells", int((c > 0).sum()))


if __name__ == "__main__":
    main()
