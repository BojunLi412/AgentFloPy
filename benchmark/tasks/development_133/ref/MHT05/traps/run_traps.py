"""Trap runner for MHT05: each listed trap is made wrong in turn; the shift vs the reference answer
is written to traps/<trap>.json together with the task tolerance."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from model import run  # noqa: E402

TOL = {"produced_temp_1yr_C": ["abs", 0.3], "produced_temp_3yr_C": ["abs", 0.3]}
TRAPS = {
    "no_mwe_rate_temp": ("MWE RATE (injection temperature) not set for the injection well", {"mwe_rate": False}),
    "cell_layer1": ("produced temperature read from the upper-layer aquifer cell at the production well instead of the MWE well temperature", {"report": "cell0"}),
    "cell_layer2": ("produced temperature read from the lower-layer aquifer cell at the production well", {"report": "cell1"}),
    "rate_m3_per_h_as_per_d": ("45 m3/h entered as 45 m3/d", {"q": 45.0}),
}


def shift(a, r, t):
    d = a - r
    lim = t[1] * abs(r) if t[0] == "rel" else t[1]
    return {"value": a, "ref": r, "shift": d, "tol": t, "tol_abs": lim, "shift_over_tol": abs(d) / lim}


if __name__ == "__main__":
    ref = json.load(open(os.path.join(os.path.dirname(HERE), "answer.json")))
    names = sys.argv[1:] or list(TRAPS)
    for name in names:
        desc, kw = TRAPS[name]
        a = run(os.path.join(HERE, "run_" + name), **kw)
        out = {"trap": desc, "kwargs": kw, "keys": {k: shift(a[k], ref[k], TOL[k]) for k in TOL}}
        out["any_key_outside_tol"] = any(v["shift_over_tol"] > 1 for v in out["keys"].values())
        json.dump(out, open(os.path.join(HERE, name + ".json"), "w"), indent=1)
        print(name, {k: round(v["shift_over_tol"], 2) for k, v in out["keys"].items()})
