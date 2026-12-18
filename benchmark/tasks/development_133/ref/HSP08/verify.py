"""Verification for HSP08: (a) forward run at the reported rate gives subsidence = 0.100 m (bisection closure);
(b) time-step refinement (180 steps) and delay-bed discretisation (ndelaycells via finer steps) of the optimum."""
import json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import model as m
CASES = {"nstp180": dict(nstp=180), "nstp45": dict(nstp=45)}


def one(n):
    ws = os.path.join(here, "verify_runs", n)
    os.makedirs(ws, exist_ok=True)
    subprocess.run([sys.executable, os.path.join(here, "model.py"), json.dumps(dict(ws=ws, **CASES[n]))], check=True,
                   capture_output=True)
    return n, json.load(open(os.path.join(ws, "result.json")))


if __name__ == "__main__":
    ref = json.load(open(os.path.join(here, "answer.json")))
    with ThreadPoolExecutor(len(CASES)) as ex:
        res = dict(ex.map(one, CASES))
    res["forward_check_subsidence_at_optimum_m"] = m.run_rate(os.path.join(here, "verify_runs", "fwd"), ref["max_rate_L_per_s"])
    res["reference"] = ref
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
