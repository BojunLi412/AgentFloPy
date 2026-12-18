"""HSB03: generates inputs/HSB03/water_levels.csv (semi-annual water levels in the two aquifers at the extensometer site).

Synthetic record, fixed seed.  Measurements on 15 March (seasonal high) and 15 September (seasonal low), 1990-2020.
"""
import os, datetime as dt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, "..", "..", "inputs", "HSB03"))


def record():
    rng = np.random.default_rng(20261007)
    dates = []
    for y in range(1990, 2021):
        dates.append(dt.date(y, 3, 15))
        if y < 2020:
            dates.append(dt.date(y, 9, 15))
    d0 = dates[0]
    days = np.array([(d - d0).days for d in dates], dtype=float)
    yr = 1990.2 + days / 365.25
    t_low = 2008.7
    # lower aquifer: decline 1990-2008, partial recovery afterwards; +-3 m seasonal swing
    trend_lo = np.where(yr <= t_low, 2.0 + (yr - 1990.2) * (-30.0 - 2.0) / (t_low - 1990.2), -30.0 + (yr - t_low) * (12.0 / (2020.2 - t_low)))
    # upper aquifer: mild decline and recovery; +-0.8 m seasonal swing
    trend_up = np.where(yr <= t_low, 6.0 + (yr - 1990.2) * (1.5 - 6.0) / (t_low - 1990.2), 1.5 + (yr - t_low) * (1.5 / (2020.2 - t_low)))
    season = np.array([1.0 if d.month == 3 else -1.0 for d in dates])
    lo = np.round(trend_lo + 3.0 * season + rng.normal(0.0, 0.30, len(dates)), 2)
    up = np.round(trend_up + 0.8 * season + rng.normal(0.0, 0.10, len(dates)), 2)
    return dates, days, up, lo


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    dates, days, up, lo = record()
    assert len(dates) == 61 and days[-1] == (dt.date(2020, 3, 15) - dt.date(1990, 3, 15)).days
    with open(os.path.join(OUT, "water_levels.csv"), "w") as f:
        f.write("date,days,head_upper_m,head_lower_m\n")
        for d, t, u, l in zip(dates, days, up, lo):
            f.write(f"{d.isoformat()},{int(t)},{u:.2f},{l:.2f}\n")
    print("wrote", len(dates), "rows; lower min", lo.min(), "on", dates[int(np.argmin(lo))], "; first", up[0], lo[0], "; last", up[-1], lo[-1], "days", days[-1])
