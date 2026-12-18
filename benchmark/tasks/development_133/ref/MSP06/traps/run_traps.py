"""Trap runs for MSP06."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model as m

TRAPS = {
    "vertical_exchange_hwva_set_to_cell_width": dict(hwva=m.DS),
    "drain_conductance_set_to_leakance": dict(drn_cond=m.DRN_LEAK),
}
if __name__ == "__main__":
    res = {n: m.run(os.path.join(here, n), **kw) for n, kw in TRAPS.items()}
    res["reference"] = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    json.dump(res, open(os.path.join(here, "results.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
