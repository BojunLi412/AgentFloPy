"""Trap runs for HFW04: each listed trap is made wrong in turn; results go to traps/<variant>.json."""
import json
from pathlib import Path

import model

HERE = Path(__file__).resolve().parent
TOL = {"t_depletion_40pct_d": ["rel", 0.05], "depletion_150d_L_per_s": ["rel", 0.03], "q_gauge_150d_m3_per_s": ["rel", 0.02]}
TRAPS = [
    ('iconvert0', 'STO ICONVERT left at 0 for the water-table sand (specific yield ignored)', 'storage_setting'),
    ('naive_depletion', 'depletion taken as Q(start) - Q(t) from the pumping run, ignoring the natural dry-season recession', 'output_extraction'),
    ('outlet_gauge', 'depletion evaluated at the model outlet instead of the gauge at the end of reach 40', 'output_extraction'),
    ('recharge_persists', 'no RCH PERIOD block for the dry season -> MF6 keeps applying the wet-season recharge', 'default_values'),
]


def answer(variant):
    r = model.answer(variant)
    return r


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
