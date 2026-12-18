"""XSI06 trap runs (python traps/run_traps.py): one wrong setup per listed trap."""
import json
import math
import shutil
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from model import HERE, run  # noqa: E402

TOL = {"pw2_months_to_250": ("abs", 2.0), "pw2_chloride_dec2034_mgL": ("rel", 0.05), "pw1_chloride_dec2034_mgL": ("rel", 0.10),
       "blend_chloride_dec2034_mgL": ("rel", 0.05), "ow5_chloride_dec2034_mgL": ("rel", 0.08)}
T = HERE / "traps"
TRAPS = [
    ("trap1_data_issue", "PW-4 placed with the coordinates as listed (easting 425, northing 1375), moved to the nearest "
     "model row because the northing is outside the model", dict(pw4="clamped")),
    ("trap2_mf6_behavior", "PW-3 simply not mentioned in the MAW period blocks after December 2029: settings of an advanced "
     "package persist per well, so PW-3 keeps pumping its December-2029 rate to the end", dict(pw3_after_2029="not_mentioned")),
    ("trap3_mf6_behavior", "creek chloride changed with a January-2027 PERIOD block that lists only the 15 tidal reaches: "
     "the block replaces the whole list, so the 12 reaches above the weir disappear", dict(creek_blocks="tidal_only")),
    ("trap4_missing_ssm", "creek given its chloride in an aux column but not added to the SSM sources: creek water still "
     "enters with no chloride", dict(creek="aux_no_ssm")),
    ("trap5_inlet_type", "tidal creek cells held at 9,500 mg/L (constant concentration) from January 2027 instead of giving "
     "the infiltrating creek water that chloride", dict(creek="cnc")),
    ("trap6_output_extraction", "chloride of a well read as the plain mean of its four screened cells instead of the "
     "flow-weighted well concentration (the blend is still weighted by the pumping rates)", "plain"),
    ("trap7_mf6_behavior", "creek chloride in an aux column named CONCENTRATION (listed in SSM): BUY only uses a column named "
     "DENSITY or named like its species (CHLORIDE), so the brackish creek keeps fresh-water density and about a "
     "quarter less creek water infiltrates", dict(creek_aux="CONCENTRATION")),
    # not a listed trap (inside the tolerance); its result goes to ../yearly_mean_rates_check.json
    ("check_yearly_mean_rates", "monthly plan replaced by yearly average rates", dict(plan_mode="annual_mean")),
]


def job(t):
    name, desc, opt = t
    try:
        a, d = run(T / ("tmp_" + name), **({} if opt == "plain" else opt))
        if opt == "plain":
            a = dict(a)
            a["pw2_chloride_dec2034_mgL"] = d["plain_mean_screen_cells_dec2034"][2]
            a["pw1_chloride_dec2034_mgL"] = d["plain_mean_screen_cells_dec2034"][1]
            a["blend_chloride_dec2034_mgL"] = d["blend_rate_weighted_of_cell_means_dec2034"]
        err = None
    except AssertionError as ex:
        a, d, err = None, None, str(ex)
    return name, a, d, err


if __name__ == "__main__":
    ref = json.loads((HERE / "answer.json").read_text())
    only = sys.argv[1:]
    todo = [t for t in TRAPS if not only or t[0] in only]
    with Pool(2) as p:
        res = p.map(job, todo, chunksize=1)
    for (name, desc, opt), (_, a, d, err) in zip(todo, res):
        sh = {}
        if a is not None:
            for k in TOL:
                v = a[k]
                sh[k] = "undefined (never exceeds)" if math.isnan(v) else round((v - ref[k]) / (TOL[k][1] * (ref[k] if TOL[k][0] == "rel" else 1.0)), 2)
            a = {k: (None if math.isnan(v) else round(v, 3)) for k, v in a.items()}
        rec = {"trap": name, "wrong_setup": desc, "options": str(opt), "answer": a, "reference": ref,
               "shift_in_units_of_tol": sh, "mf6_error": err, "diag": d}
        out = HERE / "yearly_mean_rates_check.json" if name.startswith("check_") else T / f"{name}.json"
        out.write_text(json.dumps(rec, indent=1))
        print(name, json.dumps(a), json.dumps(sh), err, flush=True)
