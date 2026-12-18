"""Trap runs for MSP05."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model

TRAPS = {
    "storativity_entered_as_ss": dict(ss3=3.0e-4),
    "water_table_layer_not_convertible": dict(iconv1=0),
    "one_time_step_per_month": dict(steps_per_month=1),
    "linear_interpolation_of_monthly_rates": dict(ts_method="linear"),
}


def one(name):
    r = model.run(os.path.join(here, name), **TRAPS[name])
    return name, {k: v for k, v in r.items() if not k.startswith("_")}


if __name__ == "__main__":
    with Pool(len(TRAPS)) as p:
        res = dict(p.map(one, TRAPS))
    res["reference"] = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    json.dump(res, open(os.path.join(here, "results.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
