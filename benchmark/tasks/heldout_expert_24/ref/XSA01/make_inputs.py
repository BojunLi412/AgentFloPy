"""XSA01 input: daily mean river stage at the west boundary (ft NAVD88), 2026-03-01 .. 2026-06-28 (120 days)."""
import os
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XSA01"))
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(7)
d = np.arange(121)                      # 1 Mar (day 0, pre-construction) .. 29 Jun (day 120)
stage = 95.2 + 1.1 * np.exp(-((d - 38) / 9.0) ** 2) + 0.8 * np.exp(-((d - 83) / 6.0) ** 2) - 0.004 * d
stage += np.cumsum(rng.normal(0, 0.03, d.size)) * 0.3
df = pd.DataFrame({"date": pd.date_range("2026-03-01", periods=d.size, freq="D").strftime("%Y-%m-%d"),
                   "stage_ft": np.round(stage, 2)})
df.to_csv(os.path.join(OUT, "river_stage_daily.csv"), index=False)
print(df.head(3), df.tail(3), df.stage_ft.min(), df.stage_ft.max())
