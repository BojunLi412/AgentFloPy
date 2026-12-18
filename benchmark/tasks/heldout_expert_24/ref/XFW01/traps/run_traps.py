"""Run every XFW01 trap variant and record the shift of each key relative to its tolerance.
Usage: python run_traps.py   (writes traps/results.json; one sub-folder per trap run)"""
import os, sys, json
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model  # noqa: E402

TOL = {"pw3_level_ft": ("abs", 1.0), "pw3_upper_sand_pct": ("abs", 2.0),
       "mw1_drawdown_ft": ("rel", 0.05), "mw2_drawdown_ft": ("rel", 0.05)}

TRAPS = {
    "T1_maw_cumulative_partial_screen": ("mf6_behavior", dict(pw3_eqn="CUMULATIVE"),
        "PW-3 MAW with CONDEQN CUMULATIVE (HK_SKIN 12, RADIUS_SKIN 1.0) and SCRN_TOP/SCRN_BOT = screen limits: MF6 "
        "silently resets the screen to the full cell (25 ft / 100 ft), so the skin acts over the layer thickness "
        "instead of the 12-ft / 30-ft screened length (connection conductances 1.7x / 2.0x too large)."),
    "T2_maw_no_flow_correction": ("mf6_behavior", dict(flow_correction=False),
        "MAW without FLOW_CORRECTION (MF6 default): once the well level is below the Upper Sand screen bottom, the "
        "inflow from that screen is still driven by (h_aquifer - h_well) instead of (h_aquifer - 60 ft)."),
    "T3_maw_pw1_not_listed_after_shutdown": ("mf6_behavior", dict(pw1_list_zero=False),
        "MAW PERIOD blocks are incremental: PW-1 omitted from the blocks after Aug 15 keeps pumping 500 gpm."),
    "T4_sto_period1_default_transient": ("mf6_behavior", dict(ss_first=False, strt=120.0),
        "STO with only TRANSIENT from period 2 (or no PERIOD block): MF6 makes period 1 TRANSIENT, so the "
        "'pre-pumping steady state' is a 1-day transient from STRT = 120 ft."),
    "T5_obs_drawdown_type": ("mf6_behavior", dict(obs_drawdown=True, strt=120.0),
        "Drawdowns read from the MF6 OBS 'drawdown' type, which is STRT - h (here 120 ft - h), not h_ss - h."),
    "T6_mw2_screen_depths_used_as_elevations": ("data_issue", dict(fix_mw2=False),
        "MW-2 screen 100/110 (depths below land surface, unit 'Lower Sand') used as elevations: MW-2 is placed in "
        "the water-table unit (layer 1) instead of the Lower Sand (layer 4)."),
    "T8_clay_kv_cm_s_without_cm_to_ft": ("unit_conversion", dict(clay_kv_factor=86400.0),
        "Blue Clay Kv 7.0e-7 cm/s converted with x86400 only (cm/d used as ft/d), Kv 30x too high."),
    "T9_cell_head_as_well_level": ("cell_vs_wellbore", dict(report_cell_head=True),
        "PW-3 water level reported as the head of its Upper Sand model cell instead of the MAW wellbore head."),
}


def shift_report(ref, val):
    out = {}
    for k, (kind, t) in TOL.items():
        d = val[k] - ref[k]
        rel = abs(d) / t if kind == "abs" else abs(d) / (t * abs(ref[k]))
        out[k] = {"value": val[k], "shift": round(d, 4), "shift_over_tol": round(rel, 2)}
    return out


def _one(args):
    name, cfg = args
    return name, model.run(os.path.join(HERE, name), cfg)


if __name__ == "__main__":
    jobs = [("reference", {})] + [(n, c) for n, (_, c, _) in TRAPS.items()]
    with ProcessPoolExecutor(max_workers=int(os.environ.get("NWORK", "8"))) as ex:
        res = dict(ex.map(_one, jobs))
    ref = res["reference"]
    report = {"reference": ref, "tol": TOL, "traps": {}}
    for n, (tt, cfg, desc) in TRAPS.items():
        r = shift_report(ref, res[n])
        report["traps"][n] = {"trap_type": tt, "cfg": cfg, "description": desc, "keys": r,
                              "max_shift_over_tol": max(v["shift_over_tol"] for v in r.values())}
    json.dump(report, open(os.path.join(HERE, "results.json"), "w"), indent=1)
    for n, v in report["traps"].items():
        print(f"{n:40s} {v['trap_type']:16s} max|shift|/tol = {v['max_shift_over_tol']:8.2f}  " +
              "  ".join(f"{k}={v['keys'][k]['value']}" for k in TOL))
    print("reference", ref)
