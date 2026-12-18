"""XTH06 verification: steady-state check (300 vs 600 years), time-step refinement, grid refinement (flow model
rebuilt at 12.5 m with the same physics), XT3D/advection-scheme sensitivity, and the nitrate-N mass balance at
steady state (inputs = seepage + creek + well + denitrification).  Writes verification.json.
"""
from __future__ import annotations

import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402
import make_inputs as MI  # noqa: E402

FINE = HERE / "ws_verify" / "flow_12p5m"
RUNS = {"base": {}, "nyears600": {"nyears": 600}, "nstp12": {"nstp": 12}, "refine2": {"flow_dir": str(FINE)},
        "xt3d_on": {"xt3d_on": True}, "upstream": {"scheme": "upstream"}}


def one(name):
    r = M.build_run(HERE / "ws_verify" / name, RUNS[name])
    return name, {k: r[k] for k in M.KEYS}


def balance(ws):
    rows = list(csv.DictReader(open(ws / "no3.bud.csv")))
    last = rows[-1]
    tin = sum(float(v) for k, v in last.items() if k.endswith("_IN") and not k.startswith(("STORAGE", "DECAY", "TOTAL")))
    tout = sum(float(v) for k, v in last.items() if k.endswith("_OUT") and not k.startswith(("STORAGE", "DECAY", "TOTAL")))
    dec = sum(float(v) for k, v in last.items() if k.startswith("DECAY") and k.endswith("_OUT"))
    sto = sum(float(v) for k, v in last.items() if k.startswith("STORAGE") and k.endswith("_OUT")) - \
        sum(float(v) for k, v in last.items() if k.startswith("STORAGE") and k.endswith("_IN"))
    kg = M.YEAR / 1000.0
    return {"inputs_kgN_yr": tin * kg, "boundary_outputs_kgN_yr": tout * kg, "denitrification_kgN_yr": dec * kg,
            "storage_change_kgN_yr": sto * kg, "closure_rel": abs(tin - tout - dec - sto) / tin,
            "columns": [k for k in last if k != "time"]}


def main():
    FINE.parent.mkdir(parents=True, exist_ok=True)
    MI.build_flow(FINE, 12.5)
    with ProcessPoolExecutor(max_workers=6) as ex:
        res = dict(ex.map(one, list(RUNS)))
    base = res["base"]
    out = {"base": base}
    for nm in RUNS:
        if nm != "base":
            out[nm] = res[nm] | {"_rel_change": {k: abs(res[nm][k] - base[k]) / abs(base[k]) for k in M.KEYS}}
            print(nm, {k: round(out[nm]["_rel_change"][k], 4) for k in M.KEYS}, flush=True)
    out["mass_balance"] = balance(HERE / "ws_verify" / "base")
    print(out["mass_balance"])
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
