"""Run every XFW04 trap variant and record key shifts relative to tolerance."""
import os, sys, json
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model  # noqa: E402

TOL = {"arrival_day_mwb": ("abs", 3.0), "peak_rise_mwb_m": ("rel", 0.05),
       "peak_day_mwb": ("abs", 4.0), "riparian_gwet_yr2_m3": ("rel", 0.20)}

TRAPS = {
    "T1_uzf_top_layer_only_standard": ("mf6_behavior", dict(uzf_layers="top_only", newton=False),
        "UZF cells only in layer 1, standard formulation: the upland layer-1 cells are dry (water table in layer 2), "
        "MF6 makes them inactive and their UZF cells apply NO infiltration (no warning, budget still closes)."),
    "T2_uzf_top_layer_only_newton": ("mf6_behavior", dict(uzf_layers="top_only"),
        "UZF only in layer 1 with Newton: water leaving the bottom of the layer-1 UZF cell is added to the dry GWF "
        "cell and drops instantly to the water table; the 9-m unsaturated part of layer 2 is skipped."),
    "T3_thti_dry_profile": ("mf6_behavior", dict(thti_mode="0.07"),
        "THTI = 0.07 (dry profile) assuming the steady-state stress period initialises the unsaturated zone (as in "
        "MODFLOW-2005 UZF1): MF6 restarts every UZF cell at THTI in the first transient period."),
    "T4_simulate_et_without_linear_gwet": ("mf6_behavior", dict(gwet="none"),
        "SIMULATE_ET without LINEAR_GWET: MF6 removes ET only from the unsaturated zone; the shallow riparian water "
        "table loses nothing to ET."),
    "T6_basin_rate_ft_as_m": ("unit_conversion", dict(basin_rate=0.82),
        "Basin infiltration 0.82 ft/d entered as 0.82 m/d."),
    "T7_monthly_time_steps": ("time_discretization", dict(nstp_per_period=3),
        "Three time steps per stress period (about monthly steps)."),
}


def shift_report(ref, val):
    out = {}
    for k, (kind, t) in TOL.items():
        d = val[k] - ref[k]
        rel = abs(d) / t if kind == "abs" else abs(d) / (t * abs(ref[k]))
        out[k] = {"value": val[k], "shift": round(d, 4), "shift_over_tol": round(rel, 2) if rel == rel else 999.0}
    return out


def _one(a):
    n, c = a
    try:
        return n, model.run(os.path.join(HERE, n), c)
    except Exception as e:  # noqa: BLE001
        return n, {"error": str(e)[-400:]}


if __name__ == "__main__":
    jobs = [("reference", {})] + [(n, c) for n, (_, c, _) in TRAPS.items()]
    with ProcessPoolExecutor(max_workers=int(os.environ.get("NWORK", "8"))) as ex:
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
