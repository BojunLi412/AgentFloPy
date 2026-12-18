"""Trap runner for HHT05: each listed trap is made wrong in turn; the shift vs the reference answer
is written to traps/<trap>.json together with the task tolerance."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from model import run  # noqa: E402

TOL = {"lake_temp_45d_C": ["abs", 0.3], "temp_mw_east_layer1_45d_C": ["abs", 0.3]}
TRAPS = {
    "no_sfe_inflow_temp": ("SFE INFLOW temperature of the creek not set (creek inflow defaults to 0 degC)", {"sfe_inflow": False}),
    "lakebed_ktf_not_per_day": ("lakebed conductivity 1.2 W/m/K entered without x86400", {"ktf_lak": 1.2}),
    "lakebed_thickness_cm": ("lakebed conduction thickness 50 cm entered as 50", {"rb_lak": 50.0}),
    "lake_floor_only": ("lake connected through its floor only (no horizontal connections to the pit walls)", {"walls": False}),
    "creek_rate_units": ("creek inflow 25 L/s entered as 25 m3/d", {"q_creek": 25.0}),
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
