"""HSI03 verification (compute node: python verify.py).  Writes verify.json."""
import json
import math
import shutil
from multiprocessing import Pool

import flopy
import numpy as np

from model import HERE, LIMIT, Q_FIXED, T1, T2, YEAR, build, run, toe, workflow

TOL = {"toe_stage1_m": ("rel", 0.07), "q_max_m3d_per_km": ("abs", 15.0), "toe_at_q_max_m": ("rel", 0.06),
       "tds_at_150_gL": ("rel", 0.25)}
CASES = {
    "reference": {},
    "dt_half (24 steps/yr)": dict(nstp_per_year=24),
    "grid_fine (dx 5 m, 40 layers, 24 steps/yr)": dict(dx=5.0, nlay=40, nstp_per_year=24),
    "open_choice_no_ELEVATION_aux_on_seabed_GHB": dict(sea="ghb_density_noelev"),
    "open_choice_ATV_for_vertical_flow_1.0_instead_of_0.25": dict(ath2="atv_as_ath"),
    "stated_in_text_upstream_instead_of_TVD": dict(scheme="UPSTREAM"),
    "not_listed_GHB_without_DENSITY_aux (stage 0 m at the seabed needs no correction)": dict(sea="ghb_no_density"),
    "not_listed_pumped_TDS_as_plain_mean_of_screen_cells": dict(extraction="cell_mean"),
    "not_listed_IMS_complexity_MODERATE": dict(ims="MODERATE"),
}


def job(name):
    if name == "monotone_scan":
        _, c1 = run(HERE / "v_scan" / "s1", T1)
        out = {}
        for q in (0.0, 60.0, 90.0, 100.0, 110.0, 120.0, 125.0, 130.0, 135.0, 140.0, 150.0, 170.0, 200.0, 250.0, 300.0):
            r, _ = run(HERE / "v_scan" / "s2", T2, c0=c1, q_km=q)
            out[q] = {"tds_max_gL": r["cw_max"], "tds_end_gL": r["cw_end"], "toe_m": r["toe_m"]}
        shutil.rmtree(HERE / "v_scan", ignore_errors=True)
        return name, out
    if name == "alt_single_simulation_two_periods":
        # stage 1 and stage 2 in ONE simulation (two stress periods) instead of a restart, at q_max and q_max + 5
        out = {}
        for q in (130.0, 135.0, Q_FIXED):
            ws = HERE / "v_single"
            sim, g = build(ws, T1, q_km=q)
            sim.tdis.nper = 2
            sim.tdis.perioddata = [(T1 * YEAR, int(T1 * 12), 1.0), (T2 * YEAR, int(T2 * 12), 1.0)]
            wel = sim.get_model("flow").get_package("WELLS")
            spd = wel.stress_period_data.get_data(0)
            wel.stress_period_data.set_data({0: [], 1: spd})
            sim.write_simulation(silent=True)
            ok, _ = sim.run_simulation(silent=True)
            assert ok
            o = np.genfromtxt(ws / "screen.csv", delimiter=",", names=True)
            cw = sum(o[f"C{k}"] * g["tk"][i] for i, k in enumerate(g["lays"])) / g["tk"].sum()
            c = flopy.utils.HeadFile(str(ws / "trans.ucn"), text="CONCENTRATION").get_data()
            out[q] = {"tds_max_gL": float(cw.max()), "tds_end_gL": float(cw[-1]), "toe_m": toe(c[-1, 0], g["xc"])}
            shutil.rmtree(ws, ignore_errors=True)
        return name, out
    tag = HERE / ("v_" + "".join(ch if ch.isalnum() else "_" for ch in name)[:40])
    ans, log = workflow(tag, **CASES[name])
    shutil.rmtree(tag, ignore_errors=True)
    return name, {"answer": ans, "runs": log}


if __name__ == "__main__":
    names = list(CASES) + ["monotone_scan", "alt_single_simulation_two_periods"]
    with Pool(8) as p:
        res = dict(p.map(job, names, chunksize=1))
    ref = res["reference"]["answer"]
    out = {"tolerances": TOL, "reference": res["reference"]}
    for n in CASES:
        if n == "reference":
            continue
        a = res[n]["answer"]
        sh = {k: round((a[k] - ref[k]) / (TOL[k][1] * (ref[k] if TOL[k][0] == "rel" else 1.0)), 3) for k in TOL}
        out[n] = {"answer": a, "shift_in_tol": sh, "runs": res[n]["runs"]}
        print(n, a, sh, flush=True)
    out["monotone_scan"] = res["monotone_scan"]
    v = [res["monotone_scan"][q]["tds_max_gL"] for q in sorted(res["monotone_scan"])]
    out["monotone_scan_is_monotone"] = bool(all(b >= a for a, b in zip(v, v[1:])))
    out["alt_single_simulation_two_periods"] = res["alt_single_simulation_two_periods"]
    print("scan", {q: round(r["tds_max_gL"], 4) for q, r in res["monotone_scan"].items()}, out["monotone_scan_is_monotone"])
    print("single", res["alt_single_simulation_two_periods"])
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
