"""Trap runs for HSP07."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model as m

TRAPS = {
    "sea_heads_freshwater_equivalent": dict(sea_head="freshwater_equivalent"),
    "no_ssm_for_sea_boundary": dict(ssm_sea=False),
    "stopped_after_20_years": dict(years=20.0),
    "recharge_inches_taken_as_cm": dict(rch=m.RCH_IN_YR * 0.01 / 365.25),
}


def one(name):
    r = m.run(os.path.join(here, name), **TRAPS[name])
    return name, {k: v for k, v in r.items() if not k.startswith("_")}


if __name__ == "__main__":
    with Pool(len(TRAPS)) as p:
        res = dict(p.map(one, TRAPS))
    res["reference"] = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    json.dump(res, open(os.path.join(here, "results.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
