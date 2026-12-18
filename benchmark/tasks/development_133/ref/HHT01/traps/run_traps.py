"""Trap runner for HHT01: each listed trap is made wrong in turn; the shift vs the reference answer
is written to traps/<trap>.json together with the task tolerance."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from model import run  # noqa: E402

TOL = {"produced_temp_end_C": ["abs", 0.3], "recovered_energy_MWh": ["rel", 0.04]}
TRAPS = {
    "no_mwe_rate_temp": ("MWE RATE (injection temperature 18 degC) not set for the injection period", {"mwe_rate": False}),
    "cell_top_aquifer_layer": ("produced temperature read from the uppermost screened aquifer cell instead of the MWE well temperature", {"report": "cell2"}),
    "energy_rel_0C": ("recovered energy computed relative to 0 degC instead of the 11 degC ambient", {"e_ref": 0.0}),
    "rate_m3h_as_m3d": ("30 m3/h entered as 30 m3/d", {"q": 30.0}),
    "recovery_sign": ("recovery-period MAW rate entered as positive (injection) instead of negative", {"recover_sign": 1.0}),
    "cond_not_per_day": ("W/m/K conductivities entered without x86400", {"wpk": 1.0}),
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
