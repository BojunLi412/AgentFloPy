import json, os
from model import run, analytic
here = os.path.dirname(os.path.abspath(__file__))
out = {"model": run(os.path.join(here, "verify", "ref")),
       "analytic_mass_balance_cfs": analytic(),
       "trap_vks_in_per_day": run(os.path.join(here, "verify", "trap_vks"), trap="vks_in_per_day")}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
print(out)
