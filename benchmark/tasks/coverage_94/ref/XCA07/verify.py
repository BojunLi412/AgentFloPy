"""XCA07 verification: multi-start + Nelder-Mead, optimiser spread, time-step refinement at fixed parameters, mass
balance of the graded mass discharge (sinks east of the property line), state checks. Writes verification.json.
python verify.py [njobs]"""
from __future__ import annotations

import json
import sys
from multiprocessing import Pool
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402
from calib_util import clean_binaries, workspace  # noqa: E402

KEYS = list(M.TOL)
STARTS = [[0.025, 0.6], [1.8, 28.0], [0.03, 25.0], [1.5, 0.7], [0.5, 2.0], [0.1, 10.0]]


def job(a):
    kind, i = a
    if kind == "ref":
        return M.solve(tag="v_ref")
    if kind == "ms":
        return M.solve(start=STARTS[i], tag=f"v_ms{i}")
    if kind == "nm":
        return M.solve(method="nm", tag="v_nm")
    if kind == "dt2":
        return M.solve(tag="v_dt2", refine_t=2)


def over_tol(d, ref):
    return {k: abs(d[k]) / (t * abs(ref[k]) if kind == "rel" else t) for k, (kind, t) in M.TOL.items() if k in d}


def main(nj):
    out = {}
    jobs = [("ref", 0)] + [("ms", i) for i in range(len(STARTS))] + [("nm", 0), ("dt2", 0)]
    with Pool(nj) as pool:
        res = pool.map(job, jobs)
    ref, extra = res[0]
    out["reference"], out["identifiability"], out["extra"] = ref, extra.pop("ident"), extra
    n = len(STARTS)
    runs = [{"start": STARTS[i], **res[1 + i][0]} for i in range(n)]
    runs.append({"start": "stated, Nelder-Mead", **res[1 + n][0], "nfev": res[1 + n][1]["nfev"]})
    out["multistart"] = runs
    out["optimiser_spread"] = {k: float(max(abs(r[k] - ref[k]) for r in runs)) for k in KEYS}
    out["optimiser_spread_over_tol"] = over_tol(out["optimiser_spread"], ref)
    a = res[-1][0]
    out["time_steps_halved_recalibrated"] = {"answer": a, "shift_over_tol": over_tol({k: a[k] - ref[k] for k in KEYS}, ref)}

    p = [ref["kd_L_per_kg"], ref["half_life_yr"]]
    b1 = M.forward(p, tag="v_s1", scenario=True)
    b2 = M.forward(p, tag="v_s2", scenario=True, refine_t=2)
    d = {"mass_discharge_line_2024_g_per_d": b2["mass_discharge"] - b1["mass_discharge"],
         "conc_mw2_2030_ug_per_L": float(b2["MW-2"][-1] - b1["MW-2"][-1])}
    out["time_step_halved_fixed_parameters"] = {"change": d, "shift_over_tol": over_tol(d, ref)}

    # mass balance east of the property line at 1 Jan 2024 (mg/d): inflow across the line = decay + storage increase
    # + outflow at the eastern boundary, all from the cell-by-cell terms of the transport budget
    ws = workspace("v_s1", HERE)
    cb = flopy.utils.CellBudgetFile(ws / "benz.cbc", precision="double")
    kk = cb.get_kstpkper()[0]
    nrow, ncol = 30, 100
    east = np.zeros((nrow, ncol), bool)
    east[:, M.LINE_COL:] = True
    terms = {}
    for t in cb.get_unique_record_names():
        name = t.decode().strip()
        if name == "FLOW-JA-FACE":
            continue
        dat = cb.get_data(text=name, kstpkper=kk)[0]
        if isinstance(dat, np.recarray):
            arr = np.zeros(nrow * ncol)
            np.add.at(arr, dat["node"] - 1, dat["q"])
            arr = arr.reshape(nrow, ncol)
        else:
            arr = np.asarray(dat).reshape(nrow, ncol)
        terms[name] = float(arr[east].sum())
    cb.close()
    out["budget_terms_east_of_line_mg_per_d"] = terms
    out["mass_balance_check_g_per_d"] = {"sum_of_sinks_east_of_line": -sum(terms.values()) / 1000.0,
                                         "graded_mass_discharge": b1["mass_discharge"]}
    adv = M.forward(p, tag="v_s1", scenario=True, variant="advective_only")["mass_discharge"]
    out["advective_part_g_per_d"] = adv
    out["state_check"] = {"min_conc_at_wells": float(min(b1[w].min() for w in M.WELLS)),
                          "max_conc_at_wells": float(max(b1[w].max() for w in M.WELLS))}
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))
    clean_binaries(HERE / "ws")
    print(json.dumps({k: v for k, v in out.items() if k not in ("identifiability", "multistart", "extra")}, indent=1))
    for r in runs:
        print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)
