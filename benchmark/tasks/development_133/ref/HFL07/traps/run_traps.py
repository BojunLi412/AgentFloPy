"""HFL07 trap runs."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_period1_not_steady_state": dict(sp1_transient=True),
    "trap2_iconvert0_no_specific_yield": dict(iconvert0=True),
    "trap3_seep_leakance_used_as_cell_conductance": dict(drn_cond_trap=True),
    "trap4_monthly_time_steps_first_step_below_half": dict(nstp=24, interpolate=False),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    r = model.run(os.path.join(here, "ws_" + name), **kw)
    res = {k: r[k] for k in ref}
    shift = {k: res[k] / ref[k] - 1 for k in ref}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "rel_shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, res, shift, flush=True)
