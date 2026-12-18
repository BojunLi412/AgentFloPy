"""XSI08 verification (python verify.py).  Writes verify.json.  The grid belongs to the delivered model; time
stepping, alternative formulations and the monotone response of the search are checked."""
import json
import math
import shutil
from multiprocessing import Pool

from model import HERE, X_HOLD, run, workflow

TOL = {"toe_2050_no_barrier_ft": ("rel", 0.05), "min_injection_afy": ("abs", 10.0),
       "tds_wells_2050_full_capacity_mgL": ("rel", 0.10)}
CASES = {
    "reference": {},
    "ats_dtmax_halved (15.2 d)": dict(dtmax=15.21875),
    "alt_fixed_5_day_steps_without_ATS": dict(nstp_fixed=5.0),
    "alt_density_from_the_TDS_aux_column (no DENSITY column)": dict(density="species_aux_only"),
}


def job(name):
    if name == "scan":
        out = {}
        for q in (0, 10, 20, 30, 40, 45, 50, 55, 60, 70, 80, 100, 125, 150):
            r = run(HERE / "v_scan", float(q))
            out[q] = {"toe_2050_ft": r["toe_2050_ft"], "tds_wells_2050_mgL": r["tds_wells_2050_mgL"]}
        return name, out, None
    if name == "ats_as_delivered":
        # second period added with one time step, ATS file not extended: which runs still terminate normally?
        out = {}
        for q in (0, 25, 50, 75, 100, 150):
            try:
                r = run(HERE / "v_ats", float(q), ats="as_delivered")
                out[q] = {"toe_2050_ft": r["toe_2050_ft"], "tds_wells_2050_mgL": r["tds_wells_2050_mgL"]}
            except AssertionError:
                out[q] = "MF6 stops with a convergence failure"
        return name, out, None
    a, log = workflow(HERE / ("v_" + "".join(ch if ch.isalnum() else "_" for ch in name)[:40]), **CASES[name])
    return name, a, log


if __name__ == "__main__":
    names = list(CASES) + ["scan", "ats_as_delivered"]
    with Pool(2) as p:
        res = {n: (a, d) for n, a, d in p.map(job, names, chunksize=1)}
    ref = res["reference"][0]
    out = {"tolerances": TOL, "reference": {"answer": ref, "runs": res["reference"][1]}}
    for n in CASES:
        if n == "reference":
            continue
        a = res[n][0]
        sh = {k: round((a[k] - ref[k]) / (TOL[k][1] * (ref[k] if TOL[k][0] == "rel" else 1.0)), 3) for k in TOL}
        out[n] = {"answer": a, "shift_in_tol": sh, "runs": res[n][1]}
        print(n, a, sh, flush=True)
    sc = res["scan"][0]
    toes = [sc[q]["toe_2050_ft"] for q in sorted(sc)]
    out["monotone_scan"] = sc
    out["monotone_scan_toe_decreases_with_rate"] = bool(all(b <= a for a, b in zip(toes, toes[1:])))
    out["hold_line_ft"] = X_HOLD
    out["ats_as_delivered (not a listed trap: partly fails loudly)"] = res["ats_as_delivered"][0]
    print("scan", {q: round(sc[q]["toe_2050_ft"], 1) for q in sorted(sc)}, out["monotone_scan_toe_decreases_with_rate"])
    print("ats", res["ats_as_delivered"][0])
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
