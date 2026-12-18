"""MFL05 trap runs."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_no_XT3D": dict(xt3d=False),
    "trap2_bearing_used_as_ANGLE1": dict(angle_trap=True),
    "trap3_k22_given_as_ratio_without_K22OVERK": dict(k22_trap=True),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    res = model.run(os.path.join(here, "ws_" + name), **kw)
    shift = {k: res[k] / ref[k] - 1 for k in ref}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "rel_shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, shift)
