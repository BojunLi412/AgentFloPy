"""HFL08 trap runs."""
import json, os, sys, warnings
warnings.filterwarnings("ignore")
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_iconvert0_no_specific_yield": dict(iconvert0=True),
    "trap2_depletion_from_pumped_run_only": dict(single_run=True),
    "trap3_reach_length_sqrt_cell_area": dict(reach_len="cellsize"),
    "trap4_monthly_time_steps": dict(nstp=12),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    r = model.run(os.path.join(here, "ws_" + name), **kw)
    res = {k: r[k] for k in ref}
    shift = {"t40_rel": res["t40_days"] / ref["t40_days"] - 1,
             "dep180_abs": res["depletion_fraction_180d"] - ref["depletion_fraction_180d"]}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, res, shift, flush=True)
