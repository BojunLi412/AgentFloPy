"""XTH02 trap runs: one model run per listed trap; shift of every key relative to its tolerance.

Writes traps/T<n>_<name>.json for each trap and traps/summary.json.
"""
from __future__ import annotations

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as M  # noqa: E402

TOL = json.loads((HERE.parent / "tol.json").read_text())

TRAPS = [
    ("T1_evt_aux", "mf6_behavior", {"evt_mode": "AUX"},
     "EVT listed in SSM as AUX with TDS=0: MF6 applies AUX concentrations to inflows only, so ET outflow leaves at "
     "the cell concentration and removes salt (AUXMIXED is needed); unlisted EVT behaves the same"),
    ("T2_ssm_record_lumped", "mf6_behavior", {"budget_all_negative_ssm": True},
     "drain salt taken as the sum of all negative entries of the GWT budget-file 'SOURCE-SINK MIX' record, which "
     "lumps every SSM package (here also GHB-E outflow)"),
    ("T3_atv_not_ath2", "mf6_behavior", {"atv_only": True},
     "vertical transverse dispersivity entered as ATV only; for horizontal flow MF6 uses ATH2, which then defaults "
     "to ATH1 = 1 m"),
    ("T4_ghb_bottom_not_in_ssm", "missing_ssm", {"drop_ghb_b": True},
     "basal GHB (8,000 mg/L upward leakage) not listed in SSM: MF6 silently uses 0 mg/L for the inflow"),
    ("T5_recharge_tds_canal", "inlet_type", {"rch_tds_equals_canal": True},
     "recharge TDS set to the canal TDS instead of the root-zone leachate TDS"),
    ("T6_canal_units_uncorrected", "data_issue", {"canal_g_per_L_uncorrected": True},
     "canal TDS file used as labelled (0.37-0.56 'mg/L'; the values are g/L)"),
    ("T7_storage_sign", "sign_convention", {"storage_sign_flip": True},
     "salt storage gain computed as STORAGE-AQUEOUS IN minus OUT (MF6 'IN' is mass released from storage)"),
    ("T8_unweighted_drain_tds", "output_extraction", {"arith_mean_conc": True},
     "drain TDS as the unweighted mean of drain-cell concentrations instead of flow-weighted"),
]


def one(i):
    if i < 0:
        return "base", M.build_run(HERE / "ws" / "base")
    name, ttype, v, desc = TRAPS[i]
    return name, M.build_run(HERE / "ws" / name, v)


def main():
    with ProcessPoolExecutor(max_workers=8) as ex:
        res = dict(ex.map(one, range(-1, len(TRAPS))))
    base = res["base"]
    summary = {"base": {k: base[k] for k in M.KEYS}, "tol": TOL, "traps": {}}
    for name, ttype, v, desc in TRAPS:
        r = res[name]
        shifts = {}
        for k in M.KEYS:
            kind, t = TOL[k]
            dv = r[k] - base[k]
            shifts[k] = {"value": r[k], "shift": dv,
                         "shift_over_tol": (abs(dv) / abs(base[k]) / t) if kind == "rel" else abs(dv) / t}
        beyond = [k for k in M.KEYS if shifts[k]["shift_over_tol"] > 1.0]
        rec = {"trap": name, "trap_type": ttype, "description": desc, "variant": v, "keys": shifts,
               "keys_beyond_tol": beyond, "normal_termination": True}
        (HERE / f"{name}.json").write_text(json.dumps(rec, indent=1))
        summary["traps"][name] = {"type": ttype, "beyond": beyond,
                                  "max_shift_over_tol": max(s["shift_over_tol"] for s in shifts.values())}
        print(name, ttype, beyond, {k: round(shifts[k]["shift_over_tol"], 2) for k in M.KEYS}, flush=True)
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
