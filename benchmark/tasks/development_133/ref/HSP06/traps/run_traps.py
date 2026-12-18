"""Trap runs for HSP06."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model as m

TRAPS = {
    "wall_only_in_layer1": dict(wall_layers=(0,)),
    "wall_effective_from_t0": dict(wall_period=0),
    "water_table_layer_confined": dict(iconvert1=0),
    "wall_k_cm_s_misconverted_x1000": dict(k_wall=m.K_WALL * 1000.0),
    "one_time_step_per_period": dict(steps_per_period=1),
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
