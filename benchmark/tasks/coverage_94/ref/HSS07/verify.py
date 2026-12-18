"""HSS07 verification -> verify.json

A. refinement in space (vertical x2, x3; horizontal x3; both) and in time (transport steps halved, horizon doubled)
B. one independent check per graded key
   mean_age_pumped_water_yr : (1) balance of age: sum(outflow x age) = water volume of the model;
                              (2) flux-weighted mean travel time of the captured particles (PRT, no dispersion);
                              (3) the same model on a uniform structured 25 m grid (DIS)
   median_travel_time_yr,
   area_100yr_zone_ha       : (1) uniform structured 25 m grid (DIS, plain Pollock cells instead of quad-refined DISV
                              cells); (2) first entry into a well cell read from the full pathlines of a run without
                              any stop option; (3) captured recharge = pumping rate
C. spread over everything the text leaves open (must stay below tol/2)
Run on a compute node:  drafts/special_sites/sr <scratch> ref/HSS07/verify.py
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import model as M  # noqa: E402
from common import scratch, shifts, clean_binaries, DRAFT  # noqa: E402

TOL = {"mean_age_pumped_water_yr": ["rel", 0.04], "median_travel_time_yr": ["rel", 0.04], "area_100yr_zone_ha": ["rel", 0.06]}

REFINE = [
    ("vertical_x2", dict(nsub=2)), ("vertical_x3", dict(nsub=3)),
    ("horizontal_x3", dict(d0=100.0 / 3)), ("horizontal_x3_vertical_x2", dict(d0=100.0 / 3, nsub=2)),
    ("transport_steps_halved", dict(nstp=400, tsmult=1.015, run_prt=False)),
    ("transport_horizon_8000yr", dict(t_end_yr=8000.0, nstp=230, run_prt=False)),
    ("lattice_25m", dict(lattice=25.0, run_gwt=False)),
]
OPEN = [
    ("flow_xt3d", dict(xt3d=True)), ("flow_newton", dict(newton=True)), ("flow_variablecv", dict(variablecv=True)),
    ("all_layers_convertible", dict(all_convertible=True)), ("flow_dvclose_1e-5", dict(flow_dvclose=1e-5)),
    # TVD: the limiter needs a looser closure on the age (0.5 d of about 50 000 d) to converge with these long steps
    ("advection_tvd", dict(scheme="TVD", gwt_dvclose=0.5, gwt_outer=200, run_prt=False)),
    ("dispersion_xt3d_off", dict(xt3d_off=True, run_prt=False)),
    ("transport_horizon_1000yr_100steps", dict(t_end_yr=1000.0, nstp=100, tsmult=1.0, run_prt=False)),
    ("release_as_head_elevation", dict(release="head", run_gwt=False)),
    ("release_at_land_surface_dropped", dict(release="ztop", run_gwt=False)),
    ("stop_at_weak_sink_instead_of_zone", dict(stop="weak", run_gwt=False)),
    ("grid_from_gridgen", dict(builder="gridgen")), ("cells_numbered_at_random", dict(numbering="shuffled")),
]
OTHER = [
    ("uniform_dis_25m", dict(builder="dis25")),
    # not permitted readings of the text, kept to show how little the age of the pumped water depends on dispersion
    ("dispersion_ath2_defaulted", dict(dsp_map="atv_only", run_prt=False)), ("no_dispersion", dict(dsp=False, run_prt=False)),
]


def run(case):
    name, var = case
    try:
        r = M.solve(var, ws=scratch("HSS07", "v_" + name))
        clean_binaries(DRAFT / "scratch" / "HSS07" / ("v_" + name))
        return name, {k: v for k, v in r.items() if k != "_age_series_yr"}
    except Exception as e:  # keep going, report the failure
        return name, {"FAILED": str(e)[-500:]}


def first_entry_check():
    """Run without any stop option, save every cell exit, and find the first time each particle is in a well cell."""
    ws = scratch("HSS07", "v_first_entry")
    r = M.solve(dict(stop="none", track_all=True, run_gwt=False), ws=ws, keep=True)
    p = r["_particles"]
    df, info = p["df"], p["info"]
    ncpl = info["ncpl"]
    lay = df["ilay"].to_numpy() - 1
    c2d = (df["icell"].to_numpy() - 1) % ncpl
    inw = (c2d == info["wcell"]) & np.isin(lay, info["wl"])
    # a record with the particle in a well cell: its time is the time of entry (exit record of the previous cell
    # carries the old cell; the first record located in a well cell is written when that cell is left or at termination),
    # so use the last record before the first well-cell record
    df = df.assign(inw=inw).sort_values(["irpt", "t"], kind="stable")
    t_first = {}
    for irpt, grp in df.groupby("irpt", sort=False):
        w = grp["inw"].to_numpy()
        if not w.any():
            continue
        i = int(np.argmax(w))
        t_first[irpt] = float(grp["t"].to_numpy()[i - 1] if i > 0 else grp["t"].to_numpy()[0])
    tw = np.array(sorted(t_first.values())) / M.YEAR
    (ws / "prt" / "prt.trk.csv").unlink()
    return {"n_captured": len(tw), "median_travel_time_yr": float(np.median(tw)),
            "area_100yr_zone_ha": float((tw < M.T_ZONE).sum() * 0.25),
            "median_without_stop_option_yr": r["median_travel_time_yr"]}


if __name__ == "__main__":
    t0 = time.time()
    ref = json.loads((M.HERE / "answer.json").read_text())
    state = json.loads((M.HERE / "reference_state.json").read_text())
    out = {"reference": ref, "tol": TOL, "refinement": {}, "open_choices": {}, "other": {}}
    with ProcessPoolExecutor(2) as ex:
        res = dict(ex.map(run, REFINE + OPEN + OTHER))
    worst = {"refinement": 0.0, "open_choices": 0.0}
    for group, cases in (("refinement", REFINE), ("open_choices", OPEN), ("other", OTHER)):
        for name, _ in cases:
            r = res[name]
            if "FAILED" in r:
                out[group][name] = r
                print(group, name, "FAILED", r["FAILED"][-200:])
                continue
            keys = {k: r[k] for k in TOL if k in r}
            s = {k: v["ratio"] for k, v in shifts({k: ref[k] for k in keys}, keys, {k: TOL[k] for k in keys}).items()}
            out[group][name] = {"answers": keys, "shift_over_tol": s,
                                "diag": {k: r[k] for k in ("_ncpl", "_nlay", "_n_well", "_status_counts", "_mean_travel_time_well_yr",
                                                           "_capture_area_check", "_age_change_last10pct", "_t_gwf", "_t_gwt", "_t_prt",
                                                           "_h_max_l1", "_budget_error_pct") if k in r}}
            if group in worst:
                worst[group] = max(worst[group], max(s.values()))
            print(group, name, {k: round(v, 4) for k, v in keys.items()}, {k: round(v, 3) for k, v in s.items()}, flush=True)
    out["worst_shift_over_tol"] = worst
    # independent checks
    chk = {}
    chk["age_balance"] = {"sum_outflow_x_age_m3": state["_age_outflow_m3"], "water_volume_m3": state["_pore_volume_m3"],
                          "relative_difference": state["_age_outflow_m3"] / state["_pore_volume_m3"] - 1}
    chk["mean_age_vs_particles"] = {"gwt_mean_age_yr": ref["mean_age_pumped_water_yr"],
                                    "prt_mean_travel_time_captured_yr": state["_mean_travel_time_well_yr"],
                                    "relative_difference": state["_mean_travel_time_well_yr"] / ref["mean_age_pumped_water_yr"] - 1}
    chk["captured_recharge_over_pumping"] = state["_capture_area_check"]
    chk["particle_volume_balance"] = {"mean_travel_time_all_particles_yr": state["_mean_tt_all_yr"] * 6144 / 6016,
                                      "water_volume_over_recharge_yr": state["_system_mean_age_yr"]}
    chk["first_entry_from_pathlines"] = first_entry_check()
    chk["first_entry_from_pathlines"]["reference_median_yr"] = ref["median_travel_time_yr"]
    chk["first_entry_from_pathlines"]["reference_area_ha"] = ref["area_100yr_zone_ha"]
    chk["uniform_dis_25m_shift_over_tol"] = out["other"]["uniform_dis_25m"].get("shift_over_tol")
    out["independent_checks"] = chk
    print(json.dumps(chk, indent=1))
    out["wall_s"] = time.time() - t0
    (M.HERE / "verify.json").write_text(json.dumps(out, indent=1, default=float))
    ok = worst["refinement"] < 0.5 and worst["open_choices"] < 0.5
    print("worst shift/tol:", worst, "-> OK" if ok else "-> CHECK", f"({out['wall_s']:.0f} s)")
