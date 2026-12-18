"""MFL06 trap runs."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_icelltype0_confined_transmissivity": dict(confined=True),
    "trap2_iconvert0_no_specific_yield": dict(iconvert=0),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    res = model.run(os.path.join(here, "ws_" + name), **kw)
    shift = {k: res[k] / ref[k] - 1 for k in ref}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "rel_shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, shift)
