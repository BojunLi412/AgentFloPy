"""Verification for MSP02: delay-bed discretisation and time-step refinement."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import model

CASES = {"ndelaycells39": dict(ndelaycells=39), "nstp480": dict(nper_steps=480),
         "ndelay39_nstp480": dict(ndelaycells=39, nper_steps=480)}


def one(name):
    r = model.run(os.path.join(here, "verify_runs", name), **CASES[name])
    return name, {k: v for k, v in r.items() if not k.startswith("_")}


if __name__ == "__main__":
    with Pool(len(CASES)) as p:
        res = dict(p.map(one, CASES))
    res["reference"] = json.load(open(os.path.join(here, "answer.json")))
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
