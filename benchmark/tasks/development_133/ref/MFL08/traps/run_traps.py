"""MFL08 trap runs."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_window_cells_IDOMAIN_0": dict(window="inactive"),
    "trap2_clay_Kv_equals_1_over_c": dict(kv_trap="1/c"),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    r = model.run(os.path.join(here, "ws_" + name), **kw)
    res = {k: r[k] for k in ref}
    shift = {k: res[k] / ref[k] - 1 for k in ref}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "rel_shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, res, shift)
