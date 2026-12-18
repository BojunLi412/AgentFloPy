"""XTH02 verification: time-step and grid refinement, XT3D / advection-scheme sensitivity, salt mass balance.

Writes verification.json next to this file.  Runs the variants in parallel (one MF6 process each).
"""
from __future__ import annotations

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402

RUNS = {"base": {}, "nstp2": {"nstp": 2}, "nstp4": {"nstp": 4}, "cell16.7": {"cell": 50.0 / 3.0},
        "cell10": {"cell": 10.0}, "cell16.7_nstp2": {"cell": 50.0 / 3.0, "nstp": 2},
        "xt3d_on": {"xt3d_on": True}, "upstream": {"scheme": "upstream"}}


def one(name):
    r = M.build_run(HERE / "ws_verify" / name, RUNS[name])
    return name, {k: float(r[k]) for k in M.KEYS} | {"_cmin": float(r["_cmin"]), "_cmax": float(r["_cmax"])}


def main():
    with ProcessPoolExecutor(max_workers=8) as ex:
        res = dict(ex.map(one, list(RUNS)))
    base = res["base"]
    out = {"base": base}
    for name in RUNS:
        if name == "base":
            continue
        out[name] = res[name]
        out[name]["_rel_change"] = {k: abs(res[name][k] - base[k]) / abs(base[k]) for k in M.KEYS}
        print(name, {k: round(out[name]["_rel_change"][k], 4) for k in M.KEYS},
              [round(res[name]["_cmin"], 1), round(res[name]["_cmax"], 1)], flush=True)
    lst = flopy.utils.Mf6ListBudget(str(HERE / "ws_verify" / "base" / "gwt.lst"),
                                    budgetkey="MASS BUDGET FOR ENTIRE MODEL")
    cum = lst.get_dataframes(diff=False)[1]
    first, last = cum.iloc[0], cum.iloc[-1]
    ins = [c for c in cum.columns if c.endswith("_IN") and not c.startswith("STORAGE") and c != "TOTAL_IN"]
    outs = [c for c in cum.columns if c.endswith("_OUT") and not c.startswith("STORAGE") and c != "TOTAL_OUT"]
    bal = (sum(last[c] - first[c] for c in ins) - sum(last[c] - first[c] for c in outs)) / 1e6
    t = np.array(lst.get_times())
    i44 = int(np.where(np.isclose(t, t[-1] - 365.0))[0][0])
    out["mass_balance"] = {
        "storage_gain_from_boundary_flux_sums_t": bal,
        "storage_gain_key_t": base["salt_storage_gain_2026_2045_tonnes"],
        "drain_salt_2045_from_list_budget_SSM_DRN_t": (cum["DRN_OUT"].iloc[-1] - cum["DRN_OUT"].iloc[i44]) / 1e6,
        "drain_salt_2045_key_t": base["drain_salt_2045_tonnes"]}
    out["mass_balance"] = {k: float(x) for k, x in out["mass_balance"].items()}
    print(out["mass_balance"])
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
