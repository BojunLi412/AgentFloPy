"""HFL04 trap runs: re-optimise Q with each trap made wrong."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_period1_not_steady_state": dict(sp1_transient=True),
    "trap2_iconvert0_no_specific_yield": dict(iconvert0=True),
    "trap3_aquitard_Kv_set_to_leakance": dict(leak_trap=True),
    "trap4_regional_head_fixed_on_model_edge": dict(ghb_as_chd=True),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    try:
        q = model.optimise(os.path.join(here, "ws_" + name), hi=400.0, **kw)
        res = {"Q_max_L_per_s": q}; shift = {"Q_rel": q / ref["Q_max_L_per_s"] - 1}
    except AssertionError as e:
        res = {"Q_max_L_per_s": None, "note": str(e)}; shift = {"Q_rel": None}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, res, shift, flush=True)
