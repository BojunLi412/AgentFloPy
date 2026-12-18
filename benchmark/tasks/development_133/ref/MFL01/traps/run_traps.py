"""MFL01 trap runs: each listed trap made wrong in isolation."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_staircase_column_faces_only": dict(faces="col"),
    "trap2_hydchr_equals_K": dict(hydchr_trap=True),
    "trap3_barrier_in_both_layers": dict(layers=(0, 1)),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    res = model.run(os.path.join(here, "ws_" + name), **kw)
    shift = {k: res[k] - ref[k] for k in ref}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, shift)
