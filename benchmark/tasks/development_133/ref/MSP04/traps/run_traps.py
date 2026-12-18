"""Trap runs for MSP04."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model

TRAPS = {
    "viscosity_reference_temperature_20C": dict(tref=20.0),
    "no_ssm_for_injection_temperature": dict(ssm_well=False),
    "bulk_heat_capacity_entered_as_solid": dict(cs=model.C_BULK / model.RHOS),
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
