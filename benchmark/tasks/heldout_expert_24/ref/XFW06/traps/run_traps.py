"""Run every XFW06 trap variant (calibration + prediction each) and record key shifts relative to tolerance."""
import os, sys, json
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model  # noqa: E402

TOL = {"k_fault_ft_per_d": ("rel", 0.10), "spring_flow_ss_cfs": ("rel", 0.03),
       "spring_flow_2yr_cfs": ("rel", 0.06), "mw5_drawdown_2yr_ft": ("rel", 0.08)}

TRAPS = {
    "T1_hfb_year2_block_without_fault": ("mf6_behavior", dict(hfb_relist_fault=False),
        "HFB PERIOD block for year 2 lists only the new grout curtain: an HFB PERIOD block replaces the whole barrier "
        "list (MF2005 HFB6 barriers were static), so the calibrated fault silently disappears in year 2."),
    "T2_obs_drawdown_type": ("mf6_behavior", dict(obs_drawdown=True),
        "MW-5 drawdown read from the MF6 OBS 'drawdown' type = STRT (1,200 ft) - h, not h_steady - h."),
    "T3_sto_period1_default_transient": ("mf6_behavior", dict(ss_first=False),
        "STO with only TRANSIENT from period 2: MF6 makes the calibration period transient (1 day from STRT)."),
    "T4_fault_K_entered_as_hydchr": ("unit_conversion", dict(hydchr_mode="k_as_hydchr"),
        "Fault-zone K (ft/d) entered directly as HYDCHR instead of K / 20 ft (1/d): the calibrated 'K' is 20x low."),
    "T5_mw11_metres_uncorrected": ("data_issue", dict(fix_mw11=False),
        "MW-11 measuring-point elevation 367.83 (metres) used as feet: head 327 ft dominates the calibration."),
    "T6_layer2_storativity_as_ss": ("storage_setting", dict(s2_as_ss=True),
        "Layer-2 storativity S = 1.5e-3 (300-ft layer) entered as specific storage: 300x too much storage."),
}


def shift_report(ref, val):
    out = {}
    for k, (kind, t) in TOL.items():
        d = val[k] - ref[k]
        rel = abs(d) / t if kind == "abs" else abs(d) / (t * abs(ref[k]))
        out[k] = {"value": val[k], "shift": round(d, 5), "shift_over_tol": round(rel, 2)}
    return out


def _one(a):
    n, c = a
    try:
        return n, model.solve(os.path.join(HERE, n), c)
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
        print(f"{n:38s} {tt:20s} max|shift|/tol = {report['traps'][n]['max_shift_over_tol']:8.2f}  " +
              "  ".join(f"{k}={r[k]['value']}" for k in TOL))
    json.dump(report, open(os.path.join(HERE, "results.json"), "w"), indent=1)
    print("reference", ref)
