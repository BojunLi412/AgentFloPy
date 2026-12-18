"""MFL03 trap runs."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_sand_iconvert0_no_specific_yield": dict(iconvert1=0),
    "trap2_period1_not_steady_state": dict(transient=False),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    res = model.run(os.path.join(here, "ws_" + name), **kw)
    shift = {k: res[k] - ref[k] for k in ref}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, res, shift)
