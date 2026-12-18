"""EPT01 verification: closed-form travel time for series flow (Pollock is exact in 1-D uniform-q cells)."""
import json, os
from model import build_run, HERE, YR
K1, K2 = 2.5e-4 * 86400, 40 * 0.3048
q = 3.5 / ((250 - 2.5) / K1 + (597.5 - 250) / K2)
t_an = (0.30 * (250 - 20) + 0.22 * (595 - 250)) / q / YR
ans = json.load(open(os.path.join(HERE, "answer.json")))
out = {"closed_form_yr": t_an, "reference_yr": ans["travel_time_yr"],
       "rel_diff": abs(ans["travel_time_yr"] - t_an) / t_an}
# legitimate alternative: travel time to the CHD cell centre (x=597.5) or the aquifer edge (x=600)
out["to_x597.5_yr"] = t_an + 0.22 * 2.5 / q / YR
out["to_x600_yr"] = t_an + 0.22 * 5.0 / q / YR
print(out)
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
