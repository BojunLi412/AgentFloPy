"""Run every XFW05 trap variant and record key shifts relative to tolerance."""
import os, sys, json, warnings
from concurrent.futures import ProcessPoolExecutor
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model  # noqa: E402

TOL = {"pz1_dh_ss_ft": ("abs", 0.1), "pz1_dd_90d_ft": ("rel", 0.05), "pz1_dd_2yr_ft": ("rel", 0.03)}

TRAPS = {
    "T1_no_variablecv": ("mf6_behavior", dict(variablecv=False),
        "NPF without VARIABLECV: MF6 computes the vertical conductance once from the FULL thickness of the "
        "water-table cell (MODFLOW-2005/USG LPF CONSTANTCV behaviour), not from its saturated thickness."),
    "T2_no_ss_confined_only": ("mf6_behavior", dict(ss_confined_only=False),
        "STO without SS_CONFINED_ONLY: MF6 also releases specific storage (Ss x saturated thickness) from "
        "water-table cells, unlike LPF where only Sy acts under unconfined conditions."),
    "T3_sto_period1_default_transient": ("mf6_behavior", dict(ss_first=False),
        "STO with only TRANSIENT from period 2: MF6 makes the pre-pumping period transient (1 day from STRT)."),
    "T4_obs_drawdown_type": ("mf6_behavior", dict(obs_drawdown=True),
        "PZ-1 drawdown read from the MF6 OBS 'drawdown' type = STRT (962 ft) - h, not h_steady - h."),
    "T5_vka_ratio_inverted": ("unit_conversion", dict(vka_ratio=False),
        "LPF VKA (LAYVKA = 1, a Kh/Kv ratio) treated as Kv/Kh (MF6 K33OVERK convention): Kv = HK x VKA."),
    "T6_one_step_first_90_days": ("time_discretization", dict(nstp=(1, 30), tsmult=(1.0, 1.05)),
        "The 90-day first pumping period solved with a single time step."),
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
        report["traps"][n] = {"trap_type": tt, "cfg": {k: str(v) for k, v in cfg.items()}, "description": desc,
                              "keys": r, "max_shift_over_tol": max(v["shift_over_tol"] for v in r.values())}
        print(f"{n:34s} {tt:20s} max|shift|/tol = {report['traps'][n]['max_shift_over_tol']:8.2f}  " +
              "  ".join(f"{k}={r[k]['value']}" for k in TOL))
    json.dump(report, open(os.path.join(HERE, "results.json"), "w"), indent=1, default=float)
    print("reference", ref)
