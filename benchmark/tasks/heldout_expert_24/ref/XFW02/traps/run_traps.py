"""Run every XFW02 trap variant (each one a full rate search) and record key shifts relative to tolerance."""
import os, sys, json
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model  # noqa: E402

TOL = {"gauge_baseline_cfs": ("rel", 0.01), "gauge_depth_baseline_ft": ("abs", 0.03),
       "max_rate_gpm": ("rel", 0.04), "depletion_pct_at_max": ("abs", 2.0)}

TRAPS = {
    "T1_sfr_no_length_conversion": ("mf6_behavior", dict(cfg=dict(length_conversion=1.0)),
        "SFR TIME_CONVERSION 86400 given but LENGTH_CONVERSION omitted: MF6 SFR ignores the model LENGTH_UNITS "
        "(feet) and evaluates Manning's equation as if lengths were metres (depth +27%)."),
    "T2_xs_stations_in_feet_as_xfraction": ("mf6_behavior", dict(cfg=dict(xs_mode="absolute")),
        "Surveyed stations (ft) entered directly as XFRACTION with RWID = 36 ft: MF6 multiplies XFRACTION by RWID, "
        "so the channel becomes 36 times wider."),
    "T3_sto_period1_default_transient": ("mf6_behavior", dict(cfg=dict(ss_first=False), check_bracket=False),
        "STO with only TRANSIENT for period 2: MF6 makes period 1 transient (1 day from STRT = land surface), so the "
        "season does not start from the pre-season steady state."),
    "T4_wel_silently_dropped_in_dry_cell_search": ("mf6_behavior", dict(cfg={}, hi=4000.0, check_bracket=False),
        "Standard formulation, bisection on [0, 4000] gpm: every trial rate above ~1,650 gpm dewaters the well cell, "
        "MF6 silently drops the WEL (zero extraction), the gauge flow returns towards baseline and the search "
        "converges on the upper bracket."),
    "T5_streambed_K_m_per_d_as_ft_per_d": ("unit_conversion", dict(cfg=dict(m_to_ft=1.0)),
        "Streambed K 0.60 m/d entered as 0.60 ft/d."),
    "T6_single_time_step_season": ("time_discretization", dict(cfg=dict(nstp=1)),
        "The 120-day season solved with one time step."),
    "T7_well_row_counted_from_south": ("grid_numbering", dict(cfg=dict(well_row_from_south=True)),
        "Well (x, y) converted to a row index counted from the southern edge (row 1 is the NORTH edge in MF6 DIS): "
        "the well lands 650 ft south of the creek instead of 1,600 ft north of it."),
}


def shift_report(ref, val):
    out = {}
    for k, (kind, t) in TOL.items():
        d = val[k] - ref[k]
        rel = abs(d) / t if kind == "abs" else abs(d) / (t * abs(ref[k]))
        out[k] = {"value": val[k], "shift": round(d, 4), "shift_over_tol": round(rel, 2)}
    return out


def _one(args):
    name, kw = args
    kw = dict(kw)
    cfg = kw.pop("cfg", {})
    try:
        return name, model.solve(os.path.join(HERE, name), cfg, **kw)
    except Exception as e:  # noqa: BLE001
        return name, {"error": str(e)[-400:]}


if __name__ == "__main__":
    jobs = [("reference", {})] + [(n, kw) for n, (_, kw, _) in TRAPS.items()]
    with ProcessPoolExecutor(max_workers=int(os.environ.get("NWORK", "8"))) as ex:
        res = dict(ex.map(_one, jobs))
    ref = res["reference"]
    report = {"reference": ref, "tol": TOL, "traps": {}}
    for n, (tt, kw, desc) in TRAPS.items():
        if "error" in res[n]:
            report["traps"][n] = {"trap_type": tt, "description": desc, "error": res[n]["error"]}
            print(n, "ERROR", res[n]["error"][-200:])
            continue
        r = shift_report(ref, res[n])
        report["traps"][n] = {"trap_type": tt, "settings": {k: v for k, v in kw.items()}, "description": desc,
                              "keys": r, "max_shift_over_tol": max(v["shift_over_tol"] for v in r.values())}
        print(f"{n:45s} {tt:20s} max|shift|/tol = {report['traps'][n]['max_shift_over_tol']:8.2f}  " +
              "  ".join(f"{k}={r[k]['value']}" for k in TOL))
    json.dump(report, open(os.path.join(HERE, "results.json"), "w"), indent=1)
    print("reference", ref)
