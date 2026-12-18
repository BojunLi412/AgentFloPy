"""Trap runs for MFW04: each listed trap is made wrong in turn; results go to traps/<variant>.json."""
import json
from pathlib import Path

import model

HERE = Path(__file__).resolve().parent
TOL = {"rise_centre_40d_m": ["rel", 0.03], "rise_obs160_120d_m": ["rel", 0.05]}
TRAPS = [
    ('iconvert0', 'STO ICONVERT left at 0 (water-table aquifer given confined storage only)', 'storage_setting'),
    ('volumetric_finf', 'basin inflow (m3/d) entered as the UZF infiltration rate per cell instead of a flux per unit area', 'unit_conversion'),
    ('uzf_persist', 'no UZF PERIOD block for the dry period -> MF6 keeps applying the basin infiltration', 'default_values'),
]


def answer(variant):
    return model.run(variant)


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
