"""HSI02 verification (run on a compute node: python verify.py).  Writes verify.json.
Refinement in time and space, the mass balance of the pumped chloride, and the choices the text leaves open."""
import json
import shutil
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from model import HERE, WIDTHS, run

TOL = {"days_to_250_seasonal": ("rel", 0.06), "cl_end_season2_mgL": ("rel", 0.15)}
fine = []
for i, w in enumerate(WIDTHS):                      # halve every cell; the well cell (20 ft) becomes 5 + 10 + 5 ft
    fine += [5.0, 10.0, 5.0] if i == 8 else [w / 2, w / 2]
CASES = {
    "reference": {},
    "dt_half (2.5 d)": dict(dt=2.5),
    "grid_fine (35 x 35 x 32, dt 2.5 d)": dict(widths=fine, nlay=32, dt=2.5),
    "open_choice_well_density_not_linked (no MAW aux / flow_package_auxiliary_name)": dict(maw_density=False),
    "alt_WEL_cells_split_by_Kh_thickness": dict(well="wel"),
    "stated_in_text_upstream_instead_of_TVD": dict(scheme="UPSTREAM"),
    "default_ims": dict(ims_default=True),
    "default_closure_criteria (BICGSTAB, MF6 default DVCLOSE / RCLOSE)": dict(ims_default="closure"),
}


def answers(a, b):
    return {"days_to_250_seasonal": a["t_exceed_d"], "cl_end_season2_mgL": a["season_end_mgL"][1],
            "days_to_250_continuous": b["t_exceed_d"], "cl_continuous_end_mgL": b["c_end_last_pumping_mgL"],
            "c_max_continuous_mgL": b["c_max_pumping_mgL"], "season_end_A": a["season_end_mgL"],
            "year_end_B": b["year_end_mgL"], "diag_A": a["diag"], "diag_B": b["diag"]}


def job(arg):
    name, sched = arg
    tag = "v_" + "".join(ch if ch.isalnum() else "_" for ch in name)[:40] + "_" + sched
    try:
        r = run(HERE / tag, keep=(name == "reference"), schedule=sched, **CASES[name])
    except AssertionError as ex:          # MF6 stopped with a convergence failure: not a silent case
        shutil.rmtree(HERE / tag, ignore_errors=True)
        return name, sched, {"failed": str(ex)}
    if name == "reference" and sched == "A":
        # mass balance of the pumped chloride: C_well = sum(q_i c_i) / sum(q_i) over the three screened cells
        mo = np.genfromtxt(HERE / tag / "maw_obs.csv", delimiter=",", names=True)
        co = np.genfromtxt(HERE / tag / "cell_obs.csv", delimiter=",", names=True)
        cw = np.genfromtxt(HERE / tag / "mwt_obs.csv", delimiter=",", names=True)["CWELL"]
        q = np.array([mo[f"Q{k}"] for k in (3, 4, 5)])
        c = np.array([co[f"C{k}"] for k in (3, 4, 5)])
        pump = mo["QWELL"] < -1.0
        fw = (q * c).sum(axis=0)[pump] / q.sum(axis=0)[pump]
        r["mass_balance_max_abs_diff_mgL"] = float(np.abs(fw - cw[pump]).max())
        r["mass_balance_max_rel_diff"] = float((np.abs(fw - cw[pump]) / np.maximum(cw[pump], 1.0)).max())
    shutil.rmtree(HERE / tag, ignore_errors=True)
    return name, sched, r


if __name__ == "__main__":
    jobs = [(n, s) for n in CASES for s in "AB"]
    with Pool(8) as p:
        res = p.map(job, jobs, chunksize=1)
    by = {}
    for n, s, r in res:
        by.setdefault(n, {})[s] = r
    ref = answers(by["reference"]["A"], by["reference"]["B"])
    out = {"tolerances": TOL, "reference": ref,
           "mass_balance_pumped_chloride": {k: by["reference"]["A"][k] for k in ("mass_balance_max_abs_diff_mgL", "mass_balance_max_rel_diff")}}
    for n in CASES:
        if n == "reference":
            continue
        if "failed" in by[n]["A"] or "failed" in by[n]["B"]:
            out[n] = {"result": "MF6 stopped with a convergence failure (not a silent wrong answer)"}
            print(n, out[n], flush=True)
            continue
        a = answers(by[n]["A"], by[n]["B"])
        a["shift_in_tol"] = {k: (None if a[k] is None else round((a[k] - ref[k]) / (ref[k] * TOL[k][1]), 3)) for k in TOL}
        out[n] = a
        print(n, a["shift_in_tol"], a["days_to_250_continuous"], a["c_max_continuous_mgL"], flush=True)
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
