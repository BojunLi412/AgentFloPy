"""XSI08 trap runs (python traps/run_traps.py): the whole workflow with one wrong setup per listed trap."""
import json
import math
import shutil
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from model import HERE, YEAR, workflow  # noqa: E402

TOL = {"toe_2050_no_barrier_ft": ("rel", 0.05), "min_injection_afy": ("abs", 10.0),
       "tds_wells_2050_full_capacity_mgL": ("rel", 0.10)}
T = HERE / "traps"
TRAPS = [
    ("trap1_mf6_behavior", "injection wells written as a period-2 block of the delivered WELLS package: a PERIOD block "
     "replaces the whole list, so the production wells stop on 1 January 2028", dict(injection="replaces_wells")),
    ("trap2_mf6_behavior", "BUY added with a species aux name (CONCENTRATION) that differs from the aux column of the "
     "delivered ocean boundary (TDS), and no DENSITY column: the ocean is silently treated as fresh water",
     dict(density="aux_name_mismatch")),
    ("trap3_density_units", "density slope in lb/ft3 per mg/L (1.6/35000) with DENSEREF left at its default 1000",
     dict(density="denseref_default")),
    ("trap4_missing_ssm", "barrier wells not listed in SSM: the injected water has TDS 0 instead of 700 mg/L",
     dict(ssm_barrier=False)),
    ("trap5_unit_conversion", "acre-feet converted as US gallons (1 acre-ft/yr = 325,851/365.25 instead of "
     "43,560/365.25 ft3/d): 7.48 times too much injection", dict(afy=325851.0 / YEAR)),
    ("trap6_time_discretization", "barrier switched on from 1 January 2025 (one stress period) instead of 1 January 2028",
     dict(start_year=0.0)),
    # not a listed trap (the request itself asks for density); its result goes to ../constant_density_as_delivered_check.json
    ("check_constant_density_as_delivered", "delivered constant-density model used as it is (no Buoyancy package)",
     dict(density="none")),
]


def job(t):
    name, desc, opt = t
    try:
        a, log = workflow(T / ("tmp_" + name), **opt)
        err = None
    except AssertionError as ex:
        a, log, err = None, [], str(ex)
    shutil.rmtree(T / ("tmp_" + name), ignore_errors=True)
    return name, a, log, err


if __name__ == "__main__":
    ref = json.loads((HERE / "answer.json").read_text())
    only = [a for a in sys.argv[1:] if not a.startswith("-n")]
    nproc = int([a[2:] for a in sys.argv[1:] if a.startswith("-n")][0]) if any(a.startswith("-n") for a in sys.argv[1:]) else 2
    todo = [t for t in TRAPS if not only or t[0] in only]
    with Pool(min(nproc, len(todo))) as p:
        res = p.map(job, todo, chunksize=1)
    for (name, desc, opt), (_, a, log, err) in zip(todo, res):
        sh = {}
        if a is not None:
            for k in TOL:
                v = a[k]
                sh[k] = "undefined (full capacity does not hold the toe)" if math.isnan(v) else round((v - ref[k]) / (TOL[k][1] * (ref[k] if TOL[k][0] == "rel" else 1.0)), 2)
            a = {k: (None if math.isnan(v) else round(v, 3)) for k, v in a.items()}
        rec = {"trap": name, "wrong_setup": desc, "options": {k: str(v) for k, v in opt.items()}, "answer": a,
               "reference": ref, "shift_in_units_of_tol": sh, "mf6_error": err,
               "runs": [{k: r[k] for k in ("q_afy", "toe_2050_ft", "tds_wells_2050_mgL", "flow_max_pct_discrepancy")} for r in log]}
        out = HERE / "constant_density_as_delivered_check.json" if name.startswith("check_") else T / f"{name}.json"
        out.write_text(json.dumps(rec, indent=1))
        print(name, json.dumps(a), json.dumps(sh), err, flush=True)
