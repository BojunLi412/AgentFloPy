"""XSI05 trap runs (compute node: python traps/run_traps.py): the whole workflow with one wrong setup per trap."""
import json
import math
import shutil
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from model import HERE, workflow  # noqa: E402

TOL = {"lens_depth_mw1_today_m": ("rel", 0.05), "lens_thinning_mw1_drought_m": ("rel", 0.10),
       "lens_depth_mw1_month60_m": ("rel", 0.05), "gallery_chloride_peak_mgL": ("rel", 0.10),
       "gallery_chloride_month60_mgL": ("rel", 0.10), "lens_thinning_mw2_channel_m": ("rel", 0.10)}
T = HERE / "traps"
TRAPS = [
    ("trap1_mf6_behavior", "new vertical transverse dispersivity 0.15 m written to ATV only: the vertical spreading of "
     "the (mostly horizontal) flow is governed by ATH2, which stays at the delivered 0.02 m", dict(dsp="atv_only")),
    ("trap2_mf6_behavior", "channel GHB with its salinity in an aux column named CONCENTRATION and no DENSITY column: "
     "BUY looks for the species name of the delivered model (SALINITY) and silently treats the channel as fresh water",
     dict(channel_kw=dict(boundary="ghb_no_density"))),
    ("trap3_mf6_behavior", "raised gallery rate written as a PERIOD block for month 13 only: MF6 keeps that list until a new "
     "block replaces it, so the gallery pumps 28 m3/d to the end of month 60", dict(drought_kw=dict(gallery_reset=False))),
    ("trap4_existing_model_setting", "scenario runs started from the delivered initial condition (aquifer full of sea "
     "water) instead of from the end state of the 20-year run", dict(start="delivered")),
    ("trap5_package_geometry", "channel cells taken as every cell touched by the outline (34 cells, 41,300 m2) instead of "
     "the cells whose centres lie inside it (19 cells, 19,300 m2)", dict(channel_kw=dict(cell_rule="touched"))),
    ("trap7_boundary_type", "dredged cells as constant head 0 m (CHD) instead of a head-dependent sea-water boundary with the "
     "stated bed conductance", dict(channel_kw=dict(boundary="chd"))),
    ("trap6_output_extraction", "lens depth read as the centre of the first cell at or above salinity 0.5 (no vertical "
     "interpolation)", dict(interpolate=False)),
]


def job(t):
    name, desc, opt = t
    try:
        a, d = workflow(T / ("tmp_" + name), **opt)
        err = None
    except AssertionError as ex:
        a, d, err = None, None, str(ex)
    shutil.rmtree(T / ("tmp_" + name), ignore_errors=True)
    return name, a, d, err


if __name__ == "__main__":
    ref = json.loads((HERE / "answer.json").read_text())
    only = sys.argv[1:]
    todo = [t for t in TRAPS if not only or t[0] in only]
    with Pool(min(8, len(todo))) as p:
        res = p.map(job, todo, chunksize=1)
    for (name, desc, opt), (_, a, d, err) in zip(todo, res):
        sh = {}
        if a is not None:
            for k in TOL:
                v = a[k]
                sh[k] = "undefined" if math.isnan(v) else round((v - ref[k]) / (TOL[k][1] * ref[k]), 2)
            a = {k: (None if math.isnan(v) else round(v, 3)) for k, v in a.items()}
        rec = {"trap": name, "wrong_setup": desc, "options": {k: str(v) for k, v in opt.items()}, "answer": a,
               "reference": ref, "shift_in_units_of_tol": sh, "mf6_error": err, "diag": d}
        (T / f"{name}.json").write_text(json.dumps(rec, indent=1))
        print(name, json.dumps(a), json.dumps(sh), err, flush=True)
