"""EPT05 verification: closed-form series vertical flow; refinement of the clay/silt units into 4 sublayers each."""
import json, os
from model import build_run, HERE, KV, POR, YR
res = 4.0 / KV[0] + 3.0 / KV[1] + 6.0 / KV[2] + 5.0 / KV[3]
q = 12.0 / res
t_an = (POR[1] * 3.0 + POR[2] * 6.0) / q / YR
ref = json.load(open(os.path.join(HERE, "answer.json")))["travel_time_yr"]
a, st, z = build_run(os.path.join(HERE, "ws_verify_nsub4"), nsub=4)
out = {"closed_form_yr": t_an, "reference_yr": ref, "rel_diff": abs(ref - t_an) / t_an,
       "nsub4_yr": a["travel_time_yr"], "nsub4_rel_diff": abs(a["travel_time_yr"] - ref) / ref,
       "note": "heads applied at the centres of the sand and gravel layers (as stated in the task)"}
print(out)
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
