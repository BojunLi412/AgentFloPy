"""Trap runs for HSP02."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model

TRAPS = {
    "default_specific_gravities_1.7_2.0": dict(sgm=1.7, sgs=2.0),
    "pcs0_entered_in_kPa": dict(pcs0=model.PCS_KPA),
    "lenses_lumped_single_24m_bed": dict(nlens=1, blens=24.0),
    "only_layer3_interbed_compaction_reported": dict(output="ib_l3"),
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
