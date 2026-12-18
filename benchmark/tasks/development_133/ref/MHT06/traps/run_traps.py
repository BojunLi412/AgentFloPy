"""Trap runner for MHT06: each listed trap is made wrong in turn; the shift vs the reference answer
is written to traps/<trap>.json together with the task tolerance."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from model import run  # noqa: E402

TOL = {"temp_mw_layer2_3yr_C": ["abs", 0.3], "max_temp_3yr_C": ["abs", 1.0]}
TRAPS = {
    "esl_uniform_thickness": ("ESL energy rate per cell computed with the 4-m layer-1 thickness for both waste layers (instead of each cell's volume)", {"esl_mode": "uniform"}),
    "bulk_vs_component_k": ("bulk conductivity 2.0 W/m/K entered as kts only with ktw = 0.6 W/m/K", {"ktw_w": 0.6}),
    "layer_index": ("monitoring well read from zero-based index 2 (model layer 3) instead of layer 2", {"mw_lay": 2}),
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
