"""Trap runs for HFW05: the trap fits are computed in parallel by run_all.py (fits.json); this script turns
them into traps/<variant>.json records (shift of each answer key relative to the reference fit)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOL = {"transmissivity_m2_per_d": ["rel", 0.04], "storativity": ["rel", 0.08]}
TRAPS = [
    ('maw_single_connection', 'one MAW connection (layer 2) with screen -2..-10 m: MF6 resets the THIEM screen to that 2 m cell', 'package_geometry'),
    ('k33_default', 'NPF K33 left at its default (= K), i.e. isotropic instead of Kv = Kh/10', 'default_values'),
    ('report_Ss_as_S', 'fitted specific storage reported as the storativity (not multiplied by b = 30 m)', 'output_extraction'),
    ('coarse_steps', 'one implicit time step per observation interval (steps ending at 0.02, 0.1, 0.3, 1.0 d)', 'time_discretization'),
]


def main():
    fits = json.loads((HERE / "fits.json").read_text())
    ref = json.loads((HERE / "answer.json").read_text())
    out = HERE / "traps"
    out.mkdir(exist_ok=True)
    for v, text, ttype in TRAPS:
        a = fits[v]
        keys, outside = {}, []
        for k, r in ref.items():
            kind, t = TOL[k]
            d = a[k] - r
            rel = d / abs(r)
            sot = abs(rel) / t if kind == "rel" else abs(d) / t
            keys[k] = {"reference": r, "trap_value": a[k], "abs_shift": d, "rel_shift": rel, "tol": [kind, t],
                       "shift_over_tol": sot}
            if sot > 1:
                outside.append(k)
        rec = {"variant": v, "trap": text, "trap_type": ttype, "keys": keys, "keys_outside_tol": outside,
               "outside_tol": bool(outside), "extra": {k: a[k] for k in a if k not in ref}}
        (out / f"{v}.json").write_text(json.dumps(rec, indent=1))
        print(v, outside, {k: round(keys[k]["shift_over_tol"], 2) for k in keys})


if __name__ == "__main__":
    main()
