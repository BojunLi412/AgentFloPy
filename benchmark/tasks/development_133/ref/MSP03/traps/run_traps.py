"""Trap runs for MSP03."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model

TRAPS = {
    "parent_cells_under_child_left_active": dict(deactivate_overlap=False),
    "no_recharge_in_child_model": dict(child_rch=False),
    "child_rows_counted_from_south": dict(y_from_top=False),
}

if __name__ == "__main__":
    res = {n: model.run(os.path.join(here, n), **kw) for n, kw in TRAPS.items()}
    res["reference"] = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    json.dump(res, open(os.path.join(here, "results.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
