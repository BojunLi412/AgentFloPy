"""Trap runs for MSP07."""
import json, os, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model

TRAPS = {
    "no_gwt_gwt_exchange": dict(gwtgwt=False),
    "bulk_density_kg_m3_with_kd_mL_g": dict(kd=model.KD),
    "decay_applied_to_sorbed_phase": dict(decay_sorbed=np.log(2.0) / model.HALF),
}

if __name__ == "__main__":
    res = {n: model.run(os.path.join(here, n), **kw) for n, kw in TRAPS.items()}
    res["reference"] = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    json.dump(res, open(os.path.join(here, "results.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
