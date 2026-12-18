"""HFL03 trap runs: re-calibrate Sy with each trap made wrong."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_iconvert0_specific_yield_ignored": dict(iconvert0=True),
    "trap2_well_screened_in_all_layers": dict(screen="all"),
    "trap3_k33_omitted_isotropic": dict(isotropic=True),
    "trap4_layer_averaged_head_instead_of_water_table_layer": dict(obs_layer=-1),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    try:
        sy = model.calibrate(os.path.join(here, "ws_" + name), **kw)
        res = {"Sy": sy}; shift = {"Sy_abs": sy - ref["Sy"], "Sy_rel": sy / ref["Sy"] - 1}
    except AssertionError as e:
        res = {"Sy": None, "note": str(e)}; shift = {"Sy_abs": None}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, res, shift, flush=True)
