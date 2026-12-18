"""Trap runs for HSP01. Model-input traps are separate runs; output traps re-use the reference run's diagnostics."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model

TRAPS = {
    "sea_face_freshwater_equivalent_heads": dict(sea_head="freshwater_equivalent"),
    "no_ssm_for_sea_chd": dict(ssm_sea=False),
    "no_spinup_fresh_initial_aquifer": dict(spinup=False, ic=0.0),
    "no_spinup_saline_initial_aquifer": dict(spinup=False, ic=model.CS),
}


def one(name):
    return name, model.run(os.path.join(here, name), **TRAPS[name])


if __name__ == "__main__":
    with Pool(len(TRAPS) + 1) as p:
        res = dict(p.map(one, list(TRAPS)))
    ref = model.run(os.path.join(here, "_reference_diagnostics"))
    res = {k: {kk: vv for kk, vv in v.items() if not kk.startswith("_")} for k, v in res.items()}
    os.makedirs(os.path.join(here, "threshold_on_tds_not_chloride"), exist_ok=True)
    res["threshold_on_tds_not_chloride"] = {"chloride_pumped_year10_mg_per_L": ref["_tds_year10_mg_per_L"],
                                            "time_chloride_exceeds_250_yr": ref["_time_tds_exceeds_250_yr"]}
    os.makedirs(os.path.join(here, "single_bottom_screen_cell"), exist_ok=True)
    res["single_bottom_screen_cell"] = {"chloride_pumped_year10_mg_per_L": ref["_bottom_cell_cl_year10"],
                                        "time_chloride_exceeds_250_yr": ref["_bottom_cell_time250"]}
    for n in ("threshold_on_tds_not_chloride", "single_bottom_screen_cell"):
        json.dump(res[n], open(os.path.join(here, n, "result.json"), "w"), indent=1)
    res["reference"] = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    json.dump(res, open(os.path.join(here, "results.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
