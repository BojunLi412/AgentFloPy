"""Trap runs for MFW02: each listed trap is made wrong in turn; results go to traps/<variant>.json."""
import json
from pathlib import Path

import model

HERE = Path(__file__).resolve().parent
TOL = {"q_gauge_with_pumping_m3_per_s": ["rel", 0.01], "stream_gain_with_pumping_L_per_s": ["rel", 0.04], "streamflow_depletion_L_per_s": ["rel", 0.04]}
TRAPS = [
    ('no_timeconv', 'SFR TIME_CONVERSION not set although the model runs in days (Manning evaluated in seconds)', 'unit_conversion'),
    ('cell_rlen', 'reach length set to the 50 m cell size instead of the length of channel inside each cell', 'package_geometry'),
    ('ghb_leakance', 'lake GHB conductance set to the lakebed leakance (K/b) without multiplying by the 2500 m2 cell area', 'package_geometry'),
]


def answer(variant):
    return model.answer(variant)


def main(only=None):
    ref = json.loads((HERE / "answer.json").read_text())
    out = HERE / "traps"
    out.mkdir(exist_ok=True)
    for v, text, ttype in TRAPS:
        if only and v not in only:
            continue
        a = answer(v)
        keys, outside = {}, []
        for k, r in ref.items():
            kind, t = TOL[k]
            d = a[k] - r
            rel = d / abs(r) if r else float("inf")
            sot = abs(rel) / t if kind == "rel" else abs(d) / t
            keys[k] = {"reference": r, "trap_value": a[k], "abs_shift": d, "rel_shift": rel, "tol": [kind, t],
                       "shift_over_tol": sot}
            if sot > 1:
                outside.append(k)
        rec = {"variant": v, "trap": text, "trap_type": ttype, "keys": keys, "keys_outside_tol": outside,
               "outside_tol": bool(outside), "extra": {k: v2 for k, v2 in a.items() if k not in ref}}
        (out / f"{v}.json").write_text(json.dumps(rec, indent=1, default=float))
        print(v, outside, {k: round(keys[k]["shift_over_tol"], 2) for k in keys})


if __name__ == "__main__":
    import sys
    main(sys.argv[1:] or None)
