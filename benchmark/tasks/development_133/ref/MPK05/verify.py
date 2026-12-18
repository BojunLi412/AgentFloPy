import json, os
from model import run, answer
here = os.path.dirname(os.path.abspath(__file__))
out = {"reference_daily": answer(run(os.path.join(here, "verify", "ref")))}
# half-day steps: nstp = 2 * days in month
import model
out["half_day_steps"] = answer(run(os.path.join(here, "verify", "dt05"), nstp_per_month=-2))
out["six_steps_per_month"] = answer(run(os.path.join(here, "verify", "dt5"), nstp_per_month=6))
out["waves_80_14"] = answer(run(os.path.join(here, "verify", "waves"), nwavesets=80, ntrail=14))
out["grid_25m"] = answer(run(os.path.join(here, "verify", "grid25"), refine=2))
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
print(json.dumps(out, indent=1))
