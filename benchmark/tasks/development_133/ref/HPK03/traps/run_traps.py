import json, os, sys
from concurrent.futures import ProcessPoolExecutor
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from model import run, answer
TRAPS = ["sto_confined", "no_time_conversion", "no_steady_start", "seepage_drn_term_only"]
tol = {"max_daily_mean_flow_m3s": 0.03, "seepage_volume_m3": 0.05}


def one(t):
    try:
        return t, answer(run(os.path.join(here, t), trap=t))
    except AssertionError:
        return t, "MF6 FAILED"


if __name__ == "__main__":
    ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    res = {}
    with ProcessPoolExecutor(5) as ex:
        for t, a in ex.map(one, TRAPS):
            if isinstance(a, str):
                res[t] = a
                continue
            rs = {k: (a[k] - ref[k]) / ref[k] for k in ref}
            res[t] = {"answer": a, "rel_shift": rs, "shift_over_tol": {k: abs(rs[k]) / tol[k] for k in ref}}
    json.dump(res, open(os.path.join(here, "trap_results.json"), "w"), indent=2)
    print(json.dumps(res, indent=1))
