"""Trap runner for HHT02: each listed trap is made wrong in turn; the shift vs the reference answer
is written to traps/<trap>.json together with the task tolerance."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from model import run  # noqa: E402

TOL = {"produced_temp_10yr_C": ["abs", 0.3], "time_below_11p5C_d": ["rel", 0.10]}
TRAPS = {
    "api_sets_gwf_aux": ("reinjection temperature written to the GWF WEL AUXVAR during the run (GWE never sees it)", {"api_target": "gwf"}),
    "chd_not_in_ssm": ("regional CHD inflow not listed in SSM (enters at 0 degC)", {"chd_in_ssm": False}),
    "dT_missing_86400": ("temperature drop computed with P in W but Q in m3/d (no s->d conversion)", {"p_w": 200.0e3 / 86400.0}),
    "arithmetic_mean_tprod": ("produced temperature taken as the arithmetic mean of the two layer cells instead of flow-weighted", {"weighting": "mean"}),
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
        out = {"trap": desc, "kwargs": kw, "keys": {k: shift(a[k], ref[k], TOL[k]) for k in TOL}}
        out["any_key_outside_tol"] = any(v["shift_over_tol"] > 1 for v in out["keys"].values())
        json.dump(out, open(os.path.join(HERE, name + ".json"), "w"), indent=1)
        print(name, {k: round(v["shift_over_tol"], 2) for k, v in out["keys"].items()})
