import json, os
from concurrent.futures import ProcessPoolExecutor
from model import run, answer
here = os.path.dirname(os.path.abspath(__file__))
CASES = {"dt_2h_reference": dict(dt_hours=2.0), "dt_1h": dict(dt_hours=1.0), "dt_0.5h": dict(dt_hours=0.5),
         "dt_4h": dict(dt_hours=4.0), "nwavesets_800": dict(nwavesets=800)}


def one(k):
    return k, answer(run(os.path.join(here, "verify", k), **CASES[k]))


if __name__ == "__main__":
    out = {}
    with ProcessPoolExecutor(5) as ex:
        for k, a in ex.map(one, CASES):
            out[k] = a
    json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
    print(json.dumps(out, indent=1))
