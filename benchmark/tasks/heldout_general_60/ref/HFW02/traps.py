"""Trap runs for HFW02: each listed trap is made wrong in turn; results go to traps/<variant>.json."""
import json
from pathlib import Path

import model

HERE = Path(__file__).resolve().parent
TOL = {"K_sand_m_per_d": ["rel", 0.04], "recharge_mm_per_yr": ["rel", 0.03]}
TRAPS = [
    ('confined_l1', 'ICELLTYPE left at 0 for the water-table layer (transmissivity from the full 22 m layer)', 'default_values'),
    ('obs_layer1', 'piezometer heads compared with layer-1 heads although the piezometers are screened in the lower sand (layer 3)', 'output_extraction'),
    ('riv_cond_per_length', 'river conductance per metre of river entered as the cell conductance (not multiplied by 50 m)', 'package_geometry'),
    ('total_gain', 'seepage-run gain compared with the river gain over the whole model length instead of between the two gauges', 'output_extraction'),
]


def answer(variant):
    r = model.fit(variant)
    return {"K_sand_m_per_d": r["K_sand_m_per_d"], "recharge_mm_per_yr": r["recharge_mm_per_yr"], "fit_cost": r["cost"]}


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
