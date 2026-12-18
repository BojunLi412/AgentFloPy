"""XSI06 verification (python verify.py).  Writes verify.json.  The grid belongs to the delivered model."""
import json
import math
from multiprocessing import Pool

from model import HERE, run

TOL = {"pw2_months_to_250": ("abs", 2.0), "pw2_chloride_dec2034_mgL": ("rel", 0.05), "pw1_chloride_dec2034_mgL": ("rel", 0.10),
       "blend_chloride_dec2034_mgL": ("rel", 0.05), "ow5_chloride_dec2034_mgL": ("rel", 0.08)}
CASES = {
    "reference": {},
    "dt_half (2 steps per month)": dict(steps_per_month=2),
    "dt_quarter (4 steps per month)": dict(steps_per_month=4),
    "open_choice_PW3_left_as_an_open_bore_with_rate_0_instead_of_inactive": dict(pw3_after_2029="rate_zero"),
    "open_choice_PW3_and_PW4_as_open_bores_with_rate_0_when_not_in_the_plan": dict(pw3_after_2029="rate_zero", pw4_before_2028="rate_zero"),
    "not_listed_yearly_average_rates_instead_of_the_monthly_plan": dict(plan_mode="annual_mean"),
    "not_listed_creek_left_as_delivered (no chloride at all)": dict(creek="as_delivered"),
}


def job(name):
    a, d = run(HERE / ("v_" + "".join(ch if ch.isalnum() else "_" for ch in name)[:40]), **CASES[name])
    return name, a, d


if __name__ == "__main__":
    with Pool(2) as p:
        res = {n: (a, d) for n, a, d in p.map(job, list(CASES), chunksize=1)}
    ref = res["reference"][0]
    out = {"tolerances": TOL, "reference": {"answer": ref, "diag": res["reference"][1]}}
    for n, (a, d) in res.items():
        if n == "reference":
            continue
        sh = {k: (None if math.isnan(a[k]) else round((a[k] - ref[k]) / (TOL[k][1] * (ref[k] if TOL[k][0] == "rel" else 1.0)), 3)) for k in TOL}
        out[n] = {"answer": a, "shift_in_tol": sh, "diag": d}
        print(n, a, sh, flush=True)
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
