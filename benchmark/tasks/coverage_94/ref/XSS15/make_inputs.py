"""XSS15: writes the solver's input files into tasks/coverage_94/inputs/XSS15/ (fixed seed, so the files are reproducible).
  field_record.csv : daily record 2022-01-01 .. 2023-12-31 (730 days): rain, potential ET, irrigation of the plot
                     (depth, start hour, duration) and the bromide concentration of the irrigation water.
                     PLANTED PROBLEM: the bromide column is labelled mg/L but holds g/L (0.12 instead of 120);
                     the request states 120 mg/L and the total dose, so the label is the one thing that is wrong.
  soil_profile.csv : the two soil horizons (depths in cm, Ks in cm/h, water contents, Brooks-Corey exponent).
"""
import sys, csv, datetime as dt
from pathlib import Path
import numpy as np
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import INPUTS

OUT = INPUTS / "XSS15"
START = dt.date(2022, 1, 1)
NDAY = 730
SPRINKLER_MM_H = 9.0
BR_MG_L = 120.0
SOIL = [  # horizon, top cm, bottom cm, Ks cm/h, theta_s, theta_r, Brooks-Corey exponent, initial theta
    ("A", 0, 100, 0.60, 0.41, 0.08, 4.5, 0.22),
    ("B", 100, 900, 3.00, 0.38, 0.05, 3.6, 0.11),
]


def record():
    rng = np.random.default_rng(20261507)
    days = [START + dt.timedelta(days=i) for i in range(NDAY)]
    doy = np.array([d.timetuple().tm_yday for d in days])
    # potential ET (mm/d): seasonal cycle with a little day-to-day noise
    pet = 2.6 - 2.3 * np.cos(2 * np.pi * (doy - 15) / 365.0) + rng.normal(0.0, 0.25, NDAY)
    pet = np.round(np.clip(pet, 0.2, None), 1)
    # rain (mm/d): wetter in winter
    pwet = 0.36 + 0.10 * np.cos(2 * np.pi * (doy - 15) / 365.0)
    wet = rng.random(NDAY) < pwet
    rain = np.where(wet, np.round(np.clip(rng.gamma(0.9, 6.5, NDAY), 0.2, 38.0), 1), 0.0)
    # irrigation of the plot: every 6 days from 25 May to 4 September, 5 h at 9 mm/h (45 mm), start 06:00;
    # three longer sets in July (12, 18 and 24 July: 6 h, 54 mm), start 05:00
    irr = np.zeros(NDAY); start = np.zeros(NDAY); hours = np.zeros(NDAY); br = np.zeros(NDAY)
    for year in (2022, 2023):
        d = dt.date(year, 5, 25)
        n = 0
        while d <= dt.date(year, 9, 4):
            i = (d - START).days
            long_set = d.month == 7 and 10 <= d.day <= 25
            hours[i] = 6.0 if long_set else 5.0
            start[i] = 5.0 if long_set else 6.0
            irr[i] = SPRINKLER_MM_H * hours[i]
            if year == 2022 and n < 2:
                br[i] = BR_MG_L / 1000.0          # <-- the planted problem: g/L under a mg/L label
            rain[i] = 0.0                          # nobody irrigates on a rainy day
            n += 1
            d += dt.timedelta(days=6)
    return days, rain, pet, irr, start, hours, br


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    days, rain, pet, irr, start, hours, br = record()
    with open(OUT / "field_record.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["date", "rain_mm", "pet_mm", "irrigation_mm", "irrigation_start_hour", "irrigation_hours", "bromide_mg_per_L"])
        for i, d in enumerate(days):
            if irr[i] > 0:
                w.writerow([d.isoformat(), f"{rain[i]:.1f}", f"{pet[i]:.1f}", f"{irr[i]:.1f}", f"{start[i]:.1f}", f"{hours[i]:.1f}", f"{br[i]:.2f}"])
            else:
                w.writerow([d.isoformat(), f"{rain[i]:.1f}", f"{pet[i]:.1f}", "0.0", "", "", ""])
    with open(OUT / "soil_profile.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["horizon", "depth_top_cm", "depth_bottom_cm", "Ks_cm_per_h", "theta_s", "theta_r", "brooks_corey_exponent", "theta_initial"])
        for r in SOIL:
            w.writerow(r)
    n_irr = [int(sum(1 for i, d in enumerate(days) if irr[i] > 0 and d.year == y)) for y in (2022, 2023)]
    print("days", len(days), "rain mm/yr", rain[:365].sum(), rain[365:].sum(), "pet mm/yr", pet[:365].sum(), pet[365:].sum())
    print("irrigations", n_irr, "gross mm", irr[:365].sum(), irr[365:].sum(), "max rain", rain.max(), "tracer days",
          [days[i].isoformat() for i in range(NDAY) if br[i] > 0])
    print("bromide dose g/m2 (gross):", sum(irr[i] * BR_MG_L / 1000.0 for i in range(NDAY) if br[i] > 0))


if __name__ == "__main__":
    main()
