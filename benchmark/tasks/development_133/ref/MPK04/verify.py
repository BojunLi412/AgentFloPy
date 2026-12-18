"""MPK04 verification: lake water-balance closure, and grid refinement (25 m) for information (grid is fixed in the text)."""
import json, os
from model import run
here = os.path.dirname(os.path.abspath(__file__))
ref = run(os.path.join(here, "run"))
fine = run(os.path.join(here, "verify_cell25"), cell=25.0)
bal = ref["gw_inflow_to_lake_m3_per_d"] + ref["_gw_outflow"] + ref["_rain"] + ref["_evap"]
out = {"reference": ref, "cell25": fine, "lake_balance_residual_m3_per_d": bal}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
print(out)
