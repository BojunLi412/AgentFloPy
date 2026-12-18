"""Trap runner for HHT04: each listed trap is made wrong in turn; the shift vs the reference answer
is written to traps/<trap>.json together with the task tolerance."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from model import run  # noqa: E402

TOL = {"pumped_temp_60d_C": ["abs", 0.25], "pumped_temp_120d_C": ["abs", 0.25]}
TRAPS = {
    "no_sfe_inflow_temp": ("SFE INFLOW temperature for the upstream river inflow not set (defaults to 0 degC)", {"set_inflow_temp": False}),
    "cell_upper_layer": ("pumped temperature read from the upper-layer aquifer cell at the well instead of the MWE well temperature", {"report": "cell0"}),
    "well_rate_units": ("50 L/s entered as 50 m3/d", {"qw": 50.0}),
    "streambed_k_m_per_s": ("streambed K 2.0e-5 m/s entered without x86400", {"rhk": 2.0e-5}),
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
