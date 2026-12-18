"""EPT02 verification: closed form t = (n b / W) ln(x1/x0), x1 = 1490 m (face of the river column)."""
import json, os, numpy as np
from model import HERE, YR
W = 0.180 / YR
t_an = 0.28 * 25.0 / W * np.log(1490.0 / 305.0) / YR
ans = json.load(open(os.path.join(HERE, "answer.json")))
out = {"closed_form_yr": t_an, "reference_yr": ans["travel_time_yr"],
       "rel_diff": abs(ans["travel_time_yr"] - t_an) / t_an,
       "to_x1495_yr": 0.28 * 25.0 / W * np.log(1495.0 / 305.0) / YR,
       "to_x1500_yr": 0.28 * 25.0 / W * np.log(1500.0 / 305.0) / YR,
       "with_365d_year": t_an * YR / 365.0}
print(out)
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
