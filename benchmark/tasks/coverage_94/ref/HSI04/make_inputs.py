"""HSI04 inputs: writes tasks/coverage_94/inputs/HSI04/lake_stage.csv (lake stage on 1 January of 1996 ... 2020).

The values are elevations in metres above sea level (negative: the basin lies below sea level).  The column
header says feet: that is the planted data problem (the lake cannot stand at -414 ft = -126 m when the aquifer
it bounds lies at -424 to -444 m and the request speaks of a stage near -414 m)."""
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[2] / "inputs" / "HSI04"
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261007)
w = rng.uniform(0.4, 1.6, 24)
drops = np.round(6.0 * w / w.sum(), 2)
drops[-1] = round(6.0 - drops[:-1].sum(), 2)          # the stage falls by exactly 6.00 m in 24 years
assert drops.min() > 0.05 and abs(drops.sum() - 6.0) < 1e-9
stage = np.concatenate([[-414.0], -414.0 - np.cumsum(drops)])
lines = ["date,lake_stage_ft_asl"] + [f"{1996 + i}-01-01,{s:.2f}" for i, s in enumerate(stage)]
(OUT / "lake_stage.csv").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
