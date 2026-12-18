"""Verification for MSP08: (a) the pumped volume from the MF6 budget equals the sum of the API-imposed daily rates;
(b) insensitivity to the nonlinear formulation and solver closure (Newton off; dvclose 1e-4)."""
import json, os, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__))
CASES = {"no_newton": dict(newton=False), "dvclose_1e-4": dict(dvclose=1e-4)}
if __name__ == "__main__":
    res = {}
    for n, kw in CASES.items():
        ws = os.path.join(here, "verify_runs", n)
        os.makedirs(ws, exist_ok=True)
        subprocess.run([sys.executable, os.path.join(here, "model.py"), json.dumps(dict(ws=ws, **kw))], check=True)
        res[n] = json.load(open(os.path.join(ws, "result.json")))
    res["reference"] = json.load(open(os.path.join(here, "answer.json")))
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
