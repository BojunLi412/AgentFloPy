"""Run every XFW03 trap variant and record key shifts relative to tolerance."""
import os, sys, json
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model  # noqa: E402

TOL = {"lake_stage_oct31_ft": ("abs", 0.02), "outlet_cessation_day": ("abs", 3.0),
       "brook_gauge_jun15_cfs": ("rel", 0.05), "lake_net_gw_inflow_acft_jun_sep": ("rel", 0.05)}

TRAPS = {
    "T1_lak_weir_time_conversion_only": ("mf6_behavior", dict(lak_conv="time_only"),
        "LAK TIME_CONVERSION 86400 given, LENGTH_CONVERSION omitted: MF6 LAK ignores the model LENGTH_UNITS and "
        "uses g = 9.81 m/s2 in the weir equation for a feet model (weir discharge x0.55)."),
    "T2_mvr_june_block_without_lake_mover": ("mf6_behavior", dict(mvr_relist=False),
        "June MVR PERIOD block lists only the new well -> brook mover: a new MVR block replaces ALL earlier movers "
        "(unlike SFR/LAK/MAW period data), so the lake outlet water silently leaves the model from June 1."),
    "T3_sto_period1_default_transient": ("mf6_behavior", dict(ss_first=False),
        "STO with only TRANSIENT from period 2: MF6 makes period 1 transient (1 day from STRT = 1048 ft), so the "
        "season does not start from the average-condition steady state."),
    "T4_weir_width_metres_as_feet": ("unit_conversion", dict(weir_width_ft=3.66),
        "Weir crest width 3.66 m entered as 3.66 ft."),
    "T5_pan_coefficient_omitted": ("default_values", dict(pan_coef=1.0),
        "Lake evaporation taken equal to class-A pan evaporation (pan coefficient 0.75 omitted)."),
    "T6_monthly_time_steps": ("time_discretization", dict(nstp_per_day=0),
        "One time step per monthly stress period: the outlet cessation cannot be resolved and storage changes lag."),
    "T7_lak_obs_sign_as_inflow": ("sign_convention", dict(flip_gw_sign=True),
        "LAK 'lak' observation (positive = loss from the lake to the aquifer, gain to GWF) reported as lake inflow."),
}


def shift_report(ref, val):
    out = {}
    for k, (kind, t) in TOL.items():
        d = val[k] - ref[k]
        rel = abs(d) / t if kind == "abs" else abs(d) / (t * abs(ref[k]))
        out[k] = {"value": val[k], "shift": round(d, 4), "shift_over_tol": round(rel, 2)}
    return out


def _one(a):
    n, c = a
    try:
        return n, model.run(os.path.join(HERE, n), c)
    except Exception as e:  # noqa: BLE001
        return n, {"error": str(e)[-400:]}


if __name__ == "__main__":
    jobs = [("reference", {})] + [(n, c) for n, (_, c, _) in TRAPS.items()]
    with ProcessPoolExecutor(max_workers=int(os.environ.get("NWORK", "4"))) as ex:
        res = dict(ex.map(_one, jobs))
    ref = res["reference"]
    report = {"reference": ref, "tol": TOL, "traps": {}}
    for n, (tt, cfg, desc) in TRAPS.items():
        if "error" in res[n]:
            report["traps"][n] = {"trap_type": tt, "cfg": cfg, "description": desc, "error": res[n]["error"]}
            print(n, "ERROR", res[n]["error"][-300:])
            continue
        r = shift_report(ref, res[n])
        report["traps"][n] = {"trap_type": tt, "cfg": cfg, "description": desc, "keys": r,
                              "max_shift_over_tol": max(v["shift_over_tol"] for v in r.values())}
        print(f"{n:42s} {tt:20s} max|shift|/tol = {report['traps'][n]['max_shift_over_tol']:8.2f}  " +
              "  ".join(f"{k}={r[k]['value']}" for k in TOL))
    json.dump(report, open(os.path.join(HERE, "results.json"), "w"), indent=1)
    print("reference", ref)
