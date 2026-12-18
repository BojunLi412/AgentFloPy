"""HSI02 trap runs (compute node: python traps/run_traps.py).  One wrong setup per listed trap; shift of every key
in units of its tolerance.  Writes one JSON per trap."""
import json
import shutil
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from model import HERE, QA_GPM, ON, OFF, run  # noqa: E402

TOL = {"days_to_250_seasonal": ("rel", 0.06), "cl_end_season2_mgL": ("rel", 0.15)}
T = HERE / "traps"
TRAPS = [
    ("trap1_mf6_behavior", "edge heads: the fresh-zone head +2.0 ft entered in every layer (MF6 heads are heads of the "
     "local water; below the interface the hydrostatic head is -0.975 ft)", dict(bnd="uniform"), dict(bnd="uniform")),
    ("trap1b_mf6_behavior_variant", "edge heads below the interface entered as SEAWAT-style equivalent freshwater heads",
     dict(bnd="efh"), dict(bnd="efh")),
    ("trap2_density_units", "densities in lb/ft3 (slope 1.56/19000 per mg/L) but DENSEREF left at its default 1000",
     dict(denseref=1000.0), dict(denseref=1000.0)),
    ("trap3_unit_conversion", "gpm converted with 1440 min/d only (7.48 gal/ft3 forgotten): 7.48 times too much pumping",
     dict(gpm_factor=1440.0), dict(gpm_factor=1440.0)),
    ("trap4_output_extraction", "chloride of the pumped water taken as the plain mean of the three screened cells instead "
     "of the flow-weighted well concentration", "cellmean", "cellmean"),
    ("trap7_inlet_type", "edge cells not held at their initial chloride: only the entering water is given the chloride of "
     "its layer (SSM); the edge cells at the interface then mix and their fixed heads no longer mean the initial pressure",
     dict(edge="ssm"), dict(edge="ssm")),
    ("trap7b_missing_ssm_variant", "edge cells with neither a fixed chloride nor an SSM entry: water entering the salt "
     "layers is fresh", dict(edge="none"), dict(edge="none")),
    ("trap6_default_values", "ADV left at its default scheme (UPSTREAM) although TVD is asked for",
     dict(scheme="UPSTREAM"), dict(scheme="UPSTREAM")),
    ("trap5_time_discretization", "seasonal schedule replaced by its annual-average rate, pumped continuously "
     f"({QA_GPM * ON / (ON + OFF):.0f} gpm)", dict(schedule="B", q_gpm=QA_GPM * ON / (ON + OFF)), dict()),
]


def job(arg):
    name, sched, opt = arg
    tag = T / ("tmp_" + name + "_" + sched)
    cell = opt == "cellmean"
    o = {} if cell else dict(opt)
    o.setdefault("schedule", sched)
    r = run(tag, **o)
    shutil.rmtree(tag, ignore_errors=True)
    if cell:
        r["t_exceed_d"] = r["t_exceed_cellmean_d"]
        r["season_end_mgL"] = r["season_end_cellmean_mgL"]
    return name, sched, r


if __name__ == "__main__":
    ref = json.loads((HERE / "answer.json").read_text())
    only = sys.argv[1:]
    TRAPS[:] = [x for x in TRAPS if not only or x[0] in only]
    jobs = [(n, "A", oa) for n, _, oa, _ in TRAPS] + [(n, "B", ob) for n, _, _, ob in TRAPS]
    with Pool(2 if only else 8) as p:
        res = p.map(job, jobs, chunksize=1)
    by = {}
    for n, s, r in res:
        by.setdefault(n, {})[s] = r
    for name, desc, oa, ob in TRAPS:
        a, b = by[name]["A"], by[name]["B"]
        ans = {"days_to_250_seasonal": a["t_exceed_d"], "cl_end_season2_mgL": a["season_end_mgL"][1],
               "days_to_250_continuous": b["t_exceed_d"]}
        sh = {}
        for k in TOL:
            sh[k] = "no exceedance in the 3 years (the reference has one)" if ans[k] is None else round((ans[k] - ref[k]) / (ref[k] * TOL[k][1]), 2)
        sh["days_to_250_continuous"] = ("null as in the reference" if ans["days_to_250_continuous"] is None
                                        else f"WRONG: a number ({ans['days_to_250_continuous']:.1f}) where the reference is null")
        rec = {"trap": name, "wrong_setup": desc, "answer": ans, "reference": ref, "shift_in_units_of_tol": sh,
               "normal_termination": True, "diag_A": a["diag"], "diag_B": b["diag"], "season_end_A": a["season_end_mgL"],
               "max_chloride_continuous_mgL": b["c_max_pumping_mgL"]}
        (T / f"{name}.json").write_text(json.dumps(rec, indent=1))
        print(name, json.dumps(ans), json.dumps(sh), flush=True)
