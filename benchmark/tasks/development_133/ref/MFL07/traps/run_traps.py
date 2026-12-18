"""MFL07 trap runs."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import model
TRAPS = {
    "trap1_storativity_entered_as_Ss": dict(ss_trap=True),
    "trap2_hourly_time_steps": dict(dt_min=60.0),
}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
for name, kw in TRAPS.items():
    r = model.run(os.path.join(here, "ws_" + name), **kw)
    res = {k: r[k] for k in ref}
    shift = {"range_w400_m_rel": res["range_w400_m"] / ref["range_w400_m"] - 1,
             "lag_w400_min_abs": res["lag_w400_min"] - ref["lag_w400_min"]}
    json.dump({"trap": name, "kwargs": kw, "answer": res, "reference": ref, "shift": shift},
              open(os.path.join(here, name + ".json"), "w"), indent=2)
    print(name, res, shift)
