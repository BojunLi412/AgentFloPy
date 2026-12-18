"""Trap runs for MFW03: each listed trap is made wrong in turn; results go to traps/<variant>.json."""
import json
from pathlib import Path

import model

HERE = Path(__file__).resolve().parent
TOL = {"lake_stage_m": ["abs", 0.003], "outlet_discharge_L_per_s": ["rel", 0.03], "net_groundwater_inflow_to_lake_m3_per_d": ["rel", 0.05]}
TRAPS = [
    ('vertical_only', 'lake connected only vertically (no HORIZONTAL connections to the aquifer cells beside the lake)', 'package_geometry'),
    ('no_timeconv', 'LAK TIME_CONVERSION not set although the model runs in days (weir flow computed with g in m/s2)', 'unit_conversion'),
    ('bedleak_is_K', 'sediment hydraulic conductivity entered as BEDLEAK (not divided by sediment thickness)', 'unit_conversion'),
]


def answer(variant):
    r = model.run(variant)
    return {"lake_stage_m": r["lake_stage_m"], "outlet_discharge_L_per_s": r["outlet_m3_per_d"] / 86.4,
            "net_groundwater_inflow_to_lake_m3_per_d": r["gw_net_into_lake_m3_per_d"]}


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
