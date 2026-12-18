"""MRD01 verification: refinement, alternative formulation, choices the text fixes.  Writes verify.json.
Heavy (2.5 m grid): run on a compute node,  python verify.py [nproc]"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path
import model

HERE = Path(__file__).resolve().parent
KEYS = model.KEYS
CASES = {
    "reference": {},
    "time_steps_halved": dict(ts_factor=2),
    "grid_2.5m": dict(refine=2),
    "grid_2.5m_time_steps_halved": dict(refine=2, ts_factor=2),
    "grid_10m_coarser": dict(delta0=10.0),
    "alt_leak_as_injection_wells": dict(leak_as_well=True),
    "choice_dsp_xt3d_off": dict(xt3d_off=True),
    "choice_adv_upstream": dict(scheme="UPSTREAM"),
}


def one(item):
    name, kw = item
    r = model.run(**kw)
    return name, {k: (v if isinstance(v, list) else float(v) if v is not None else None) for k, v in r.items()}


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    with Pool(n) as p:
        res = dict(p.map(one, CASES.items(), chunksize=1))
    ref = res["reference"]
    out = {}
    for name in CASES:
        r = res[name]
        out[name] = {"keys": {k: r[k] for k in KEYS}, "rel_change": {k: (r[k] - ref[k]) / ref[k] for k in KEYS},
                     "balance_residual_kg": r["_balance_residual_kg"], "runtime_s": r["_runtime_s"],
                     "mass_balance_kg": {k: r[k] for k in ("_leak_in_kg", "mass_removed_kg", "_chd_out_kg", "_decay_kg", "_stored_end_kg")}}
        print(name, {k: round(r[k], 4) for k in KEYS}, {k: round(v, 4) for k, v in out[name]["rel_change"].items()},
              round(r["_runtime_s"], 1))
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
