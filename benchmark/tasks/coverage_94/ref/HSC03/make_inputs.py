"""HSC03: writes the two data files of the task (no model is provided).
 transect.csv              one line per 10 m of the transect: hydraulic conductivity and recharge
 sea_level_projection.csv  projected mean sea level, 2025-2100, every 5 years, in mm above the 2025 level
"""
from pathlib import Path
import numpy as np
OUT = Path(__file__).resolve().parent.parent.parent / "inputs" / "HSC03"


def transect():
    """x from the quay wall (0 m) inland to 2000 m: 10 m columns up to 500 m, 25 m columns beyond.
    K in m/d (coastal sand, finer inland), recharge in mm/yr (port, dunes, farmland)."""
    edges = np.concatenate([np.arange(0.0, 500.0, 10.0), np.arange(500.0, 2000.0 + 1e-9, 25.0)])
    x0, x1 = edges[:-1], edges[1:]
    xc = 0.5 * (x0 + x1)
    k = 14.0 + 31.0 / (1.0 + np.exp((xc - 650.0) / 90.0)) + 4.0 * np.sin(2 * np.pi * xc / 260.0)
    k = np.round(k, 1)
    rch = np.where(xc < 250.0, 100.0, np.where(xc < 700.0, 400.0, 250.0))
    return x0, x1, k, rch


def sea_level():
    yr = np.arange(2025, 2101, 5)
    mm = np.round(3.6 * (yr - 2025) + 0.105 * (yr - 2025) ** 2, 0)             # 0 ... 861 mm
    return yr, mm


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    x0, x1, k, rch = transect()
    assert len(x0) == 110
    with open(OUT / "transect.csv", "w") as f:
        f.write("x_from_m,x_to_m,k_horizontal_m_per_d,recharge_mm_per_yr\n")
        for a, b, kk, r in zip(x0, x1, k, rch):
            f.write(f"{a:.0f},{b:.0f},{kk:.1f},{r:.0f}\n")
    yr, mm = sea_level()
    with open(OUT / "sea_level_projection.csv", "w") as f:
        f.write("year,sea_level_mm_above_2025\n")
        for y, m in zip(yr, mm):
            f.write(f"{y},{m:.0f}\n")
    print("written", OUT)


if __name__ == "__main__":
    main()
