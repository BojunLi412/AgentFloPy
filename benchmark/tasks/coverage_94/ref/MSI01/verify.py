"""MSI01 verification (compute node: python verify.py).  Writes verify.json.
Grid / time-step refinement, alternative formulations of the sea boundary, solver tightness, strip width, and the
sharp-interface limit."""
import json
import shutil
from multiprocessing import Pool

from model import BOT, HERE, KH, Q1, RHO_F, RHO_S, TOP, run

TOL = {"toe_year40_m": ("rel", 0.05), "toe_year50_m": ("rel", 0.05), "cl_mw_year50_mgL": ("rel", 0.10)}
DBD = dict(outer_dvclose=1e-3, inner_dvclose=1e-4, rcloserecord=[1e-3, "strict"], under_relaxation="DBD",
           under_relaxation_theta=0.7, under_relaxation_kappa=0.1, under_relaxation_gamma=0.2,
           under_relaxation_momentum=0.0)
CASES = {
    "reference": {},
    "dt_half (20 steps/yr)": dict(nstp_per_year=20),
    "grid_fine (160 x 48, 20 steps/yr)": dict(ncol=160, nlay=48, nstp_per_year=20),
    "alt_ghb_density_from_conc_aux": dict(sea="conc_aux"),
    "alt_ghb_equivalent_freshwater_head": dict(sea="efh"),
    "tighter_solver (flow 1e-9/1e-10, transport 1e-6/1e-7)": dict(
        ims_f=dict(outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=[1e-9, "strict"]),
        ims_t=dict(outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-7, "strict"])),
    "strip_100m_wide_instead_of_1m": dict(width=100.0),
    "stated_in_text_upstream_instead_of_TVD": dict(scheme="UPSTREAM"),
    "not_listed_xt3d_off (the request now names the full dispersion tensor)": dict(xt3d_off=True),
    # sharp-interface limit: isotropic, small dispersion, fine grid, 60 years
    "limit_aL2_aT0.2": dict(ncol=160, nlay=48, nstp_per_year=20, aL=2.0, aT=0.2, kv=KH, t1=60.0, t2=1.0, ims_t=DBD),
    "limit_aL1_aT0.1": dict(ncol=160, nlay=48, nstp_per_year=20, aL=1.0, aT=0.1, kv=KH, t1=60.0, t2=1.0, ims_t=DBD),
}


def job(name):
    tag = HERE / ("v_" + "".join(ch if ch.isalnum() else "_" for ch in name)[:40])
    try:
        a, d = run(tag, **CASES[name])
    except AssertionError as ex:
        a, d = None, {"error": str(ex)}
    shutil.rmtree(tag, ignore_errors=True)
    return name, a, d


if __name__ == "__main__":
    with Pool(8) as p:
        res = p.map(job, list(CASES), chunksize=1)
    by = {n: (a, d) for n, a, d in res}
    ref = by["reference"][0]
    out = {"tolerances": TOL, "reference": {"answer": ref, "diag": by["reference"][1]}}
    for n, (a, d) in by.items():
        if n == "reference" or n.startswith("limit"):
            continue
        out[n] = {"answer": a, "shift_in_tol": {k: round((a[k] - ref[k]) / (ref[k] * TOL[k][1]), 3) for k in ref}, "diag": d}
        print(n, out[n]["shift_in_tol"], flush=True)
    delta = (RHO_S - RHO_F) / RHO_F
    out["analytical_limit"] = {
        "sharp_interface_toe_m (K*delta*B^2/(2q))": KH * delta * (TOP - BOT) ** 2 / (2 * Q1),
        "model_toe_m_isotropic_aL2_aT0.2": by["limit_aL2_aT0.2"][0] and by["limit_aL2_aT0.2"][0]["toe_year40_m"],
        "model_toe_m_isotropic_aL1_aT0.1": by["limit_aL1_aT0.1"][0] and by["limit_aL1_aT0.1"][0]["toe_year40_m"],
        "diag": [by["limit_aL2_aT0.2"][1], by["limit_aL1_aT0.1"][1]]}
    print(out["analytical_limit"], flush=True)
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
