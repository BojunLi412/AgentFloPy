"""XSA03 input: 2025 planned monthly volumes per production well (acre-ft) with one record keyed in gallons."""
import os
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XSA03"))
os.makedirs(OUT, exist_ok=True)
months = pd.period_range("2025-01", "2025-12", freq="M")
days = np.array([m.days_in_month for m in months])
shape = np.array([0.70, 0.72, 0.82, 0.95, 1.10, 1.30, 1.45, 1.42, 1.20, 0.95, 0.78, 0.71])
base = {"PW-1": 560.0, "PW-2": 760.0, "PW-3": 420.0}      # gpm, annual-average demand
rows = []
for w, g in base.items():
    for m, d, s in zip(months, days, shape):
        vol = g * s * d * 1440.0 / 325851.43          # acre-ft
        rows.append((str(m), w, round(vol, 1)))
df = pd.DataFrame(rows, columns=["month", "well_id", "planned_acft"])
total = df.planned_acft.sum()
# hidden issue: PW-2, 2025-07 was keyed in US gallons
k = df.index[(df.month == "2025-07") & (df.well_id == "PW-2")][0]
true = df.loc[k, "planned_acft"]
df["planned_acft"] = df["planned_acft"].astype(object)
df.loc[k, "planned_acft"] = int(round(true * 325851.43))
df.to_csv(os.path.join(OUT, "planned_monthly_2025.csv"), index=False)
print("annual total (true) acft:", round(total, 1), "planted record:", df.loc[k].tolist(), "true", true)
