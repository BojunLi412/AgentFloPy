"""XSA02 input: daily weather record (precipitation and Makkink reference evapotranspiration, mm/d), 1 Apr - 31 Jul 2025."""
import os
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XSA02"))
os.makedirs(OUT, exist_ok=True)
nd = 122
rng = np.random.default_rng(11)
P = np.where(rng.random(nd) < 0.33, rng.gamma(1.0, 7.0, nd), 0.0)
P[[30, 31, 75]] = [28.0, 15.0, 42.0]
ET = 1.8 + 2.6 * np.sin(np.pi * np.arange(nd) / nd) + rng.normal(0, 0.3, nd)
df = pd.DataFrame({"date": pd.date_range("2025-04-01", periods=nd, freq="D").strftime("%Y-%m-%d"),
                   "precip_mm": np.round(P, 1), "makkink_et_mm": np.round(np.clip(ET, 0.3, None), 1)})
df.to_csv(os.path.join(OUT, "weather_daily_2025.csv"), index=False)
print(df.describe())
