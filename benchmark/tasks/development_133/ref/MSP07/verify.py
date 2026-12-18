"""Verification for MSP07: time-step refinement and the dispersion XT3D choice (grid is specified in the task)."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import model

CASES = {"dt10": dict(dt=10.0), "dt2": dict(dt=2.0), "dsp_xt3d_off": dict(xt3d_off=True)}

if __name__ == "__main__":
    res = {n: model.run(os.path.join(here, "verify_runs", n), **kw) for n, kw in CASES.items()}
    res["reference"] = json.load(open(os.path.join(here, "answer.json")))
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
