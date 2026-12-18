"""Trap runs for MFW05: each listed trap is made wrong in turn; results go to traps/<variant>.json."""
import json
from pathlib import Path

import model

HERE = Path(__file__).resolve().parent
TOL = {"drawdown_PW_upper_m": ["rel", 0.03], "drawdown_PE_upper_m": ["rel", 0.03], "drawdown_PW_lower_m": ["rel", 0.03]}
TRAPS = [
    ('hydchr_is_K', 'fault-zone K entered as the HFB hydraulic characteristic (not divided by the 1.5 m width)', 'unit_conversion'),
    ('all_layers', 'HFB applied in every layer although the fault is not a barrier in the lower sand', 'package_geometry'),
    ('dis_staircase', 'north-aligned grid with a staircase HFB along the oblique fault and no true-length correction', 'package_geometry'),
]


def answer(variant):
    if variant.startswith("dis_"):
        return model.run_dis(variant)
    return model.run_disv(variant)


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
