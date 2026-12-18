"""MCA01 trap runs: each trap is a full recalibration with the wrong setting; shift of every key relative to its
tolerance. Writes one json per trap in this folder."""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as M  # noqa: E402
from calib_util import clean_binaries  # noqa: E402

TRAPS = [
    ("1_unit_conversion", "unit_conversion", "pump_no_conversion",
     "Pumping rates given in L/s entered as m3/d (no factor 86.4), in the calibration and in the prediction."),
    ("2_objective_definition", "objective_definition", "unweighted",
     "Plain sum of squared residuals (heads in m, gain in L/s) instead of residuals divided by their standard deviations."),
    ("3_default_values", "default_values", "confined_default",
     "NPF ICELLTYPE left at 0 (confined, transmissivity = K x 50 m) instead of unconfined (K x saturated thickness)."),
]
EXTRA = []   # (comparing the gain in m3/d with L/s data was also tried: the model then dries cells, so it is not silent)


def shift(ans, ref):
    out = {}
    for k, (kind, tol) in M.TOL.items():
        d = ans[k] - ref[k]
        rel = abs(d) / (tol * abs(ref[k]) if kind == "rel" else tol)
        out[k] = {"trap": ans[k], "reference": ref[k], "shift_over_tol": round(rel, 2)}
    return out


def main():
    ref, _ = M.solve(tag="t_ref")
    for name, typ, variant, text in TRAPS + EXTRA:
        ans, extra = M.solve(variant=variant, tag="t_" + variant)
        sh = shift(ans, ref)
        worst = max(v["shift_over_tol"] for v in sh.values())
        rec = {"trap": name, "type": typ, "what": text, "keys": sh, "max_shift_over_tol": worst,
               "moves_a_key_beyond_tol": bool(worst > 1.0)}
        (HERE / f"{name}.json").write_text(json.dumps(rec, indent=1))
        print(name, {k: v["shift_over_tol"] for k, v in sh.items()})
    clean_binaries(HERE.parent / "ws")


if __name__ == "__main__":
    main()
