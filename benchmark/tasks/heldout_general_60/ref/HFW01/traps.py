"""Trap runs for HFW01: each listed trap is made wrong in turn; results go to traps/<variant>.json."""
import json
from pathlib import Path

import model

HERE = Path(__file__).resolve().parent
TOL = {"peak_lake_stage_m": ["abs", 0.02], "lake_stage_30d_m": ["abs", 0.01], "weir_outflow_30d_m3": ["rel", 0.03]}
TRAPS = [
    ('storm_persists', 'no UZF PERIOD block after the storm -> MF6 keeps applying 150 mm/d', 'default_values'),
    ('sfr_no_timeconv', 'SFR TIME_CONVERSION not set although the model runs in days', 'unit_conversion'),
    ('lak_no_timeconv', 'LAK TIME_CONVERSION not set (weir equation evaluated with g in m/s2)', 'unit_conversion'),
    ('iconvert0', 'STO ICONVERT left at 0 for the water-table layer', 'storage_setting'),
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
