"""ESP04 verification: closed-form ramp solution and grid/time refinement."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import model
res = {"closed_form": {"head_rise_obs_day1p5_m": model.closed_form(1.5), "head_rise_obs_day4_m": model.closed_form(4.0)},
       "dx12.5_dt0.005": model.run(os.path.join(here, "verify_runs", "fine"), dx=12.5, dt=0.005),
       "dx50_dt0.05": model.run(os.path.join(here, "verify_runs", "coarse"), dx=50.0, dt=0.05),
       "reference": json.load(open(os.path.join(here, "answer.json")))}
json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)
print(json.dumps(res, indent=1))
