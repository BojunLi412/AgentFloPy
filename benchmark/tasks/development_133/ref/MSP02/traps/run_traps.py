"""Trap runs for MSP02."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model

TRAPS = {
    "single_12m_bed_rnb1": dict(nlens=1, blens=12.0),
    "pcs0_positive_sign": dict(pcs0=+model.PC_BELOW),
    "storage_1_per_ft_used_as_1_per_m": dict(ssv=model.SSV * model.FT, sse=model.SSE * model.FT, sscg=model.SSK_CG * model.FT),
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
