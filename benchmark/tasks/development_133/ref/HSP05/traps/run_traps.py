"""Trap runs for HSP05."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model

TRAPS = {
    "parent_cells_under_child_left_active": dict(deactivate=False),
    "no_gwt_gwt_exchange": dict(gwtgwt=False),
    "bulk_density_kg_m3_with_kd_mL_g": dict(kd=model.KD),
    "no_decay_of_sorbed_phase": dict(decay_sorbed=0.0),
    "ath2_defaults_to_ath1": dict(ath2=None),   # vertical transverse given to ATV only; ATH2 defaults to ATH1 (1 m)
}


def one(name):
    return name, model.run(os.path.join(here, name), **TRAPS[name])


if __name__ == "__main__":
    with Pool(len(TRAPS)) as p:
        res = dict(p.map(one, TRAPS))
    res = {k: {kk: vv for kk, vv in v.items() if not kk.startswith("_")} for k, v in res.items()}
    ref = model.run(os.path.join(here, "_reference_diagnostics"))
    n = "layer1_cell_concentration_not_flow_weighted"
    os.makedirs(os.path.join(here, n), exist_ok=True)
    res[n] = {"fw_conc_pumped_year15_ug_per_L": ref["_layer1_conc_year15"], "time_pumped_exceeds_5ug_per_L_yr": ref["_layer1_time5"]}
    json.dump(res[n], open(os.path.join(here, n, "result.json"), "w"), indent=1)
    res["reference"] = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    json.dump(res, open(os.path.join(here, "results.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
