"""Trap runs for HSP03 (each in its own process: libmf6 holds global state)."""
import json, os, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__))
TRAPS = {
    "rule_applied_one_day_late": dict(lag=1),
    "rate_written_to_BOUND_not_Q": dict(write_bound=True),
    "aquifer_left_confined_no_sy": dict(iconvert=0),
    "rows_counted_from_south": dict(flip_rows=True),
    "no_steady_initial_state": dict(steady_init=False),
}
if __name__ == "__main__":
    res = {}
    for n, kw in TRAPS.items():
        ws = os.path.join(here, n)
        os.makedirs(ws, exist_ok=True)
        subprocess.run([sys.executable, os.path.join(os.path.dirname(here), "model.py"), json.dumps(dict(ws=ws, **kw))], check=True)
        res[n] = json.load(open(os.path.join(ws, "result.json")))
    res["reference"] = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    json.dump(res, open(os.path.join(here, "results.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
