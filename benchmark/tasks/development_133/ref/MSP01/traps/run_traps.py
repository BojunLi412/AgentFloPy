"""Trap runs for MSP01: each listed trap made wrong, everything else as in the reference."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model

TRAPS = {
    "sea_face_freshwater_equivalent_heads": dict(sea_head="freshwater_equivalent"),
    "no_ssm_for_sea_chd": dict(ssm_sea=False),
}


def one(name):
    r = model.run(os.path.join(here, name), **TRAPS[name])
    r.pop("_toe_history", None)
    return name, r


if __name__ == "__main__":
    with Pool(len(TRAPS)) as p:
        res = dict(p.map(one, TRAPS))
    res["reference"] = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    json.dump(res, open(os.path.join(here, "results.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
