"""MFL02 trap runs: each listed trap made wrong in isolation."""
import json, os, sys, warnings
warnings.filterwarnings("ignore")
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_river_as_GHB_no_bottom": dict(riv_as_ghb=True),
    "trap2_capture_from_total_river_flux": dict(capture_from_total=True),
    "trap3_reach_length_sqrt_cell_area": dict(reach_len="cellsize"),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    res = model.run(os.path.join(here, "ws_" + name), **kw)
    res = {k: v for k, v in res.items() if not k.startswith("_")}
    shift = {k: res[k] - ref[k] for k in ref}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, res, shift)
