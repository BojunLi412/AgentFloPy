"""Trap runner for HHT06: each listed trap is made wrong in turn; the shift vs the reference answer
is written to traps/<trap>.json together with the task tolerance."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from model import run  # noqa: E402

TOL = {"bhe_mean_temp_25yr_C": ["abs", 0.3], "temp_mw_layer4_25yr_C": ["abs", 0.3]}
TRAPS = {
    "bhe_sign_positive": ("BHE energy rate entered as positive (heat injection) instead of extraction", {"bhe_rate_cell": 25.0 * 10.0 * 86400.0}),
    "bhe_no_length": ("25 W/m applied per cell without multiplying by the 10 m of borehole in the cell", {"bhe_rate_cell": -25.0 * 86400.0}),
    "uniform_ic": ("initial temperature uniform 9.5 degC instead of the undisturbed geotherm", {"ic": "uniform"}),
    "chd_uniform_temp": ("west/east CHD inflow temperature set to 9.5 degC in all aquifer layers instead of the geotherm of each layer", {"chd_temp": __import__("numpy").full(16, 9.5)}),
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
        a = run(os.path.join(HERE, "ws_" + name), **kw)
        out = {"trap": desc, "kwargs": {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in kw.items()}, "keys": {k: shift(a[k], ref[k], TOL[k]) for k in TOL}}
        out["any_key_outside_tol"] = any(v["shift_over_tol"] > 1 for v in out["keys"].values())
        json.dump(out, open(os.path.join(HERE, name + ".json"), "w"), indent=1)
        print(name, {k: round(v["shift_over_tol"], 2) for k, v in out["keys"].items()})
