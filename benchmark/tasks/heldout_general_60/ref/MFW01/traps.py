"""Trap runs for MFW01: each listed trap is made wrong in turn; results go to traps/<variant>.json."""
import json
from pathlib import Path

import model

HERE = Path(__file__).resolve().parent
TOL = {"wellbore_drawdown_20d_m": ["rel", 0.03], "pct_from_lower_aquifer_20d": ["abs", 1.0]}
TRAPS = [
    ('skin_only', 'MAW CONDEQN SKIN chosen for the damaged zone (MF6 SKIN omits the Thiem aquifer loss; CUMULATIVE is Thiem + skin)', 'cell_vs_wellbore'),
    ('iconvert0', 'STO ICONVERT left at 0 for the water-table sand (specific yield ignored)', 'storage_setting'),
    ('cell_head', 'well water level taken from the GWF cell instead of the MAW head', 'cell_vs_wellbore'),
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
