"""MFL04 trap runs."""
import json, os, sys, warnings
warnings.filterwarnings("ignore")
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_parent_child_CL12_half_parent_width": dict(cl_trap=True),
    "trap2_vertical_HWVA_width_not_area": dict(vert_trap=True),
    "trap3_GNC_ghost_node_in_fine_cell": dict(gnc_swap=True),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
extra = {"info_no_GNC_at_all": dict(gnc=False), "info_parent_child_HWVA_parent_width": dict(hw_trap=True)}
for name, kw in {**TRAPS, **extra}.items():
    r = model.run(os.path.join(here, "ws_" + name), **kw)
    res = {k: r[k] for k in model.KEYS}
    shift = {k: res[k] - ref[k] for k in ref}
    if name in TRAPS:
        json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "shift": shift},
                  open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, shift)
