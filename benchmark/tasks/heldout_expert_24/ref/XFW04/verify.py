"""Independent verification of XFW04 (writes verification.json).
- time refinement: daily -> 12-hour steps;  grid refinement: 50 m -> 16.7 m cells (MW-B and basin edges stay on
  cell centres / faces);  UZF numerics: NTRAILWAVES/NWAVESETS 15/60 -> 7/40 and 30/100
- UZF water balance of the basin cells (infiltration = recharge to GWF + UZ storage change + UZ ET) over 2 years
- analytical check: kinematic wetting-front arrival at the water table beneath the basin,
  t = L / v, v = q / (theta(q) - theta_i), theta(q) = thtr + (thts - thtr) (q / vks)^(1/eps)
"""
import os, sys, json
import numpy as np
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model  # noqa: E402
import flopy  # noqa: E402

TOL = {"arrival_day_mwb": ("abs", 3.0), "peak_rise_mwb_m": ("rel", 0.05),
       "peak_day_mwb": ("abs", 4.0), "riparian_gwet_yr2_m3": ("rel", 0.20)}
VARS = {"reference": {}, "dt_12h": dict(nstp_per_period="half"), "grid_16m": dict(cell_div=3),
        "waves_7_40": dict(ntrail=7, nwavesets=40), "waves_30_100": dict(ntrail=30, nwavesets=100)}


def _one(a):
    n, c = a
    c = dict(c)
    if c.get("nstp_per_period") == "half":
        c["nstp_per_period"] = None
        c["half_day"] = True
    try:
        return n, model.run(os.path.join(HERE, "verify_runs", n), c)
    except Exception as e:  # noqa: BLE001
        return n, {"error": str(e)[-400:]}


def checks(ref):
    ws = os.path.join(HERE, "verify_runs", "reference")
    u = flopy.utils.CellBudgetFile(os.path.join(ws, "xfw04.uzf.cbc"))
    times = np.array(u.get_times())
    dts = np.diff(np.concatenate([[0.0], times]))
    tot = {}
    for nm in ("INFILTRATION", "GWF", "STORAGE", "UZET", "REJ-INF"):
        v = 0.0
        for n, k in enumerate(u.get_kstpkper()):
            if times[n] <= 1.0 + 1e-9:
                continue
            v += float(u.get_data(kstpkper=k, text=nm)[0]["q"].sum()) * dts[n]
        tot[nm] = v
    q = model.CFG["basin_rate"]
    qbg = model.CFG["finf_bg_mm_yr"] / 1000.0 / 365.25
    th_q = model.THTR + (model.THTS - model.THTR) * (q / model.VKS) ** (1.0 / model.EPS)
    th_i = model.thti_eq(qbg)
    v = q / (th_q - th_i)
    hds = flopy.utils.HeadFile(os.path.join(ws, "xfw04.hds"))
    h0 = hds.get_data(totim=hds.get_times()[0])
    nr, nc, d, top, botm = model.geometry()
    wt = model.water_table(h0, botm, 15, 12)          # cell under the basin centre (x 625, y 725)
    L = 150.0 - wt
    # model-side arrival: first day the recharge to GWF from the basin UZF columns exceeds 2x its initial value
    sim, gwf, info = model.build(os.path.join(HERE, "verify_runs", "rebuild"), {})
    cols = [n for (k, i, j), n in info["ids"].items() if info["in_basin"](i, j)]
    rech = []
    for kk in u.get_kstpkper():
        gq = u.get_data(kstpkper=kk, text="GWF")[0]
        rech.append(-float(gq["q"][np.isin(gq["node"] - 1, cols)].sum()))
    rech = np.array(rech)
    t_arr = float(times[np.where(rech > 2 * rech[0])[0][0]] - 1.0)
    return {"uzf_2yr_volumes_m3": tot, "uzf_closure_m3": sum(tot.values()), "model_basin_recharge_arrival_day": t_arr,
            "front_velocity_m_per_d": v, "uz_thickness_below_basin_m": L, "front_arrival_day_analytic": L / v,
            "note": "MW-B lies 175 m down-gradient of the basin edge; its 0.5-m rise follows the front arrival "
                    "by the lateral spreading time"}


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=5) as ex:
        res = dict(ex.map(_one, VARS.items()))
    ref = res["reference"]
    out = {"runs": res, "max_shift_over_tol": {}, "checks": checks(ref)}
    for n, v in res.items():
        if "error" in v:
            continue
        out["max_shift_over_tol"][n] = {k: round(abs(v[k] - ref[k]) / (t if kind == "abs" else t * abs(ref[k])), 3)
                                        for k, (kind, t) in TOL.items()}
    json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))
