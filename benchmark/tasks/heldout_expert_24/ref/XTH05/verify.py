"""XTH05 verification (each case runs the with-basin / no-basin pair):
time-step refinement (12 steps/month), grid refinement (50/3 ft cells keep the creek line, basin edges and BW-2 at
cell centres), alternative formulation = the identical model built in metres instead of feet (tests every unit
conversion: water/solid densities, conductivities, SFR Manning conversions), XT3D on, upstream advection.
Writes verification.json."""
from __future__ import annotations

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402

RUNS = {"base": {}, "nstp12": {"nstp": 12}, "refine3": {"refine": 3}, "metres": {"metres": True},
        "xt3d_on": {"xt3d_on": True}, "upstream": {"scheme": "upstream"}}


def one(name):
    r = M.run_pair(HERE / "ws_verify" / name, RUNS[name])
    return name, {k: r[k] for k in M.KEYS}


def main():
    with ProcessPoolExecutor(max_workers=6) as ex:
        res = dict(ex.map(one, list(RUNS)))
    base = res["base"]
    out = {"base": base}
    for nm in RUNS:
        if nm != "base":
            out[nm] = res[nm] | {"_change": {k: res[nm][k] - base[k] for k in M.KEYS}}
            print(nm, {k: round(out[nm]["_change"][k], 4) for k in M.KEYS}, flush=True)
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
