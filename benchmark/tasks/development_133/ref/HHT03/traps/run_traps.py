"""Trap runner for HHT03: every trap is re-solved with the full bisection; shifts vs tol to traps/<trap>.json."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from model import solve  # noqa: E402

TOL = {"max_rate_L_per_s": ["rel", 0.05], "extraction_temp_5yr_C": ["abs", 0.3]}
TRAPS = {
    "brewery_rate_units": ("brewery pumping 3 L/s entered as 3 m3/d", {"qn": 3.0}),
    "cond_not_per_day": ("W/m/K conductivities entered without x86400", {"wpk": 1.0}),
    "cs_kJ_as_J": ("solid heat capacity 0.88 kJ/kg/K entered as 0.88", {"cs": 0.88}),
    "neighbour_upper_cell": ("neighbour's water temperature taken from its upper-layer cell instead of flow-weighted", {"weighting": "upper"}),
}


def shift(a, r, t):
    d = a - r
    lim = t[1] * abs(r) if t[0] == "rel" else t[1]
    return {"value": a, "ref": r, "shift": d, "tol": t, "tol_abs": lim, "shift_over_tol": abs(d) / lim}


if __name__ == "__main__":
    ref = json.load(open(os.path.join(os.path.dirname(HERE), "answer.json")))
    for name in sys.argv[1:] or list(TRAPS):
        desc, kw = TRAPS[name]
        a = solve(os.path.join(HERE, "run_" + name), **kw)
        keys = {k: shift(a[k], ref[k], TOL[k]) for k in TOL if k in a}
        out = {"trap": desc, "kwargs": kw, "keys": keys, "full_result": a,
               "any_key_outside_tol": any(v["shift_over_tol"] > 1 for v in keys.values())}
        json.dump(out, open(os.path.join(HERE, name + ".json"), "w"), indent=1)
        print(name, {k: round(v["shift_over_tol"], 2) for k, v in keys.items()}, flush=True)
