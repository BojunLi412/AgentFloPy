"""XSI05 verification (compute node: python verify.py).  Writes verify.json.
The grid is part of the delivered model, so only the time step is refined; the other checks are alternative
formulations of the changes the request asks for."""
import json
import shutil
from multiprocessing import Pool

import flopy
import numpy as np

from model import (ATV_NEW, HERE, INPUTS, MONTH, MW1, grid_info, lens_depth, load, prepare, read_factors, run_sim,
                   stage_today, workflow, clean)

TOL = {"lens_depth_mw1_today_m": ("rel", 0.05), "lens_thinning_mw1_drought_m": ("rel", 0.10),
       "lens_depth_mw1_month60_m": ("rel", 0.05), "gallery_chloride_peak_mgL": ("rel", 0.10),
       "gallery_chloride_month60_mgL": ("rel", 0.10), "lens_thinning_mw2_channel_m": ("rel", 0.10)}
CASES = {
    "reference": {},
    "dt_half (480 / 2 per month / 240 steps)": dict(today_kw=dict(nstp=480), drought_kw=dict(steps_per_month=2), channel_kw=dict(nstp=240)),
    "alt_drought_recharge_by_time_series_multiplier": dict(drought_kw=dict(method="timeseries")),
    "alt_channel_density_from_SALINITY_aux": dict(channel_kw=dict(boundary="ghb_salinity_aux")),
    "open_choice_recharge_kept_on_channel_cells": dict(channel_kw=dict(keep_recharge=True)),
    "not_listed_channel_without_SSM_entry": dict(channel_kw=dict(ssm=False)),
}


def single_simulation():
    """Alternative formulation: spin-up and drought in ONE simulation (61 stress periods) instead of a restart."""
    ws = HERE / "v_single"
    ws, sim = prepare(ws, None, "ath2_and_atv", ATV_NEW)
    gwf, gwt = sim.get_model("gwf_rakai"), sim.get_model("gwt_rakai")
    f = read_factors()
    pd0 = sim.tdis.perioddata.get_data()[0]
    sim.tdis.nper = 61
    sim.tdis.perioddata = [(float(pd0[0]), int(pd0[1]), 1.0)] + [(MONTH, 1, 1.0)] * 60
    base = gwf.get_package("RCH").stress_period_data.get_data(0)
    spd = {0: base}
    for m in range(60):
        r = base.copy()
        r["recharge"] = base["recharge"] * f[m]
        spd[m + 1] = r
    gwf.get_package("RCH").stress_period_data.set_data(spd)
    gal0 = gwf.get_package("GALLERY").stress_period_data.get_data(0)
    boost = gal0.copy()
    boost["q"] = -28.0 / len(gal0)
    gwf.get_package("GALLERY").stress_period_data.set_data({0: gal0, 13: boost, 25: gal0})
    d = run_sim(sim, ws)
    u = flopy.utils.HeadFile(str(ws / "gwt_rakai.ucn"), text="CONCENTRATION")
    kk = u.get_kstpkper()
    mg, zc, gal = grid_info(sim)
    i1 = mg.intersect(*MW1)
    c = [u.get_data(kstpkper=k)[:, 0, :] for k in kk]
    out = {"lens_depth_mw1_today_m": lens_depth(c[0], zc, i1),
           "lens_thinning_mw1_drought_m": lens_depth(c[0], zc, i1) - lens_depth(c[24], zc, i1),
           "lens_depth_mw1_month60_m": lens_depth(c[60], zc, i1),
           "gallery_chloride_peak_mgL": max(float(np.mean(x[0, gal]) * 19000.0) for x in c[1:]),
           "gallery_chloride_month60_mgL": float(np.mean(c[60][0, gal]) * 19000.0)}
    lst = (ws / "gwt_rakai.lst").read_text()
    import re
    pdis = [abs(float(x)) for x in re.findall(r"PERCENT DISCREPANCY =\s+([-\d.E+]+)", lst)]
    out["transport_max_pct_discrepancy"] = max(pdis)
    shutil.rmtree(ws, ignore_errors=True)
    return out


def job(name):
    if name == "alt_single_simulation":
        return name, single_simulation(), None
    a, d = workflow(HERE / ("v_" + "".join(ch if ch.isalnum() else "_" for ch in name)[:40]), **CASES[name])
    return name, a, d


if __name__ == "__main__":
    names = list(CASES) + ["alt_single_simulation"]
    with Pool(8) as p:
        res = {n: (a, d) for n, a, d in p.map(job, names, chunksize=1)}
    ref = res["reference"][0]
    out = {"tolerances": TOL, "reference": {"answer": ref, "diag": res["reference"][1]}}
    for n, (a, d) in res.items():
        if n == "reference":
            continue
        sh = {k: round((a[k] - ref[k]) / (TOL[k][1] * ref[k]), 3) for k in TOL if k in a}
        out[n] = {"answer": a, "shift_in_tol": sh, "diag": d}
        print(n, sh, flush=True)
    # analytical context: Dupuit-Ghyben-Herzberg lens of a strip island, depth at the centre = 40 * sqrt(R a^2 / (K * 41))
    out["analytical_context"] = {
        "strip_island_sharp_interface_depth_m (R 1.6 mm/d, half-width 230 m, K 20 / 40 / 60 m/d)":
            [round(40 * (1.6e-3 * 230.0 ** 2 / (K * 41.0)) ** 0.5, 2) for K in (20.0, 40.0, 60.0)],
        "model_depth_of_half_sea_water_at_MW1_m": ref["lens_depth_mw1_today_m"],
        "model_max_head_m": res["reference"][1]["today"]["head_max_m"]}
    print(out["analytical_context"])
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
