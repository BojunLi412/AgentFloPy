"""Trap runner for MHT04: each listed trap is made wrong in turn; the shift vs the reference answer
is written to traps/<trap>.json together with the task tolerance."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from model import run  # noqa: E402

TOL = {"temp_mw1_150d_C": ["abs", 1.0], "temp_mw2_150d_C": ["abs", 1.0]}
TRAPS = {
    "no_uze_infiltration_temp": ("UZE INFILTRATION temperature not set (infiltrating water defaults to 0 degC)", {"set_inf_temp": False}),
    "vks_m_per_s": ("vertical Ksat 1.75e-5 m/s entered without x86400 (infiltration rejected)", {"vks": 1.75e-5}),
    "finf_per_cell_volume": ("18.5 L/s split per UZF cell as a volume rate (m3/d per cell) instead of a flux per unit area", {"finf": 18.5e-3 * 86400 / 64}),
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
