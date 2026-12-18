"""Trap runs for HFW03: each listed trap is made wrong in turn; results go to traps/<variant>.json."""
import json
from pathlib import Path

import model

HERE = Path(__file__).resolve().parent
TOL = {"Q_min_per_well_L_per_s": ["rel", 0.03], "min_wellbore_level_12Lps_m": ["abs", 0.3]}
TRAPS = [
    ('confined', 'ICELLTYPE left at 0 (transmissivity from the full 25 m thickness)', 'default_values'),
    ('hydchr_is_K', 'sheet-pile K entered as the HFB hydraulic characteristic (not divided by the 0.1 m thickness)', 'unit_conversion'),
    ('riv_cell_area', 'river conductance computed with the cell area instead of channel width x length', 'package_geometry'),
    ('cell_head', 'pumping water level taken from the GWF cell head instead of the MAW well-bore head', 'cell_vs_wellbore'),
]


def answer(variant):
    r = model.solve(variant)
    return {"Q_min_per_well_L_per_s": r["Q_min_per_well_L_per_s"], "min_wellbore_level_12Lps_m": r["min_wellbore_level_12Lps_m"],
            "pit_max_head_12Lps_m": r["pit_max_head_12Lps_m"]}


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
