"""HPT03 traps: (1) RELEASE_TIME_FREQUENCY 30 d left running for the whole 6-yr simulation (releases must stop
after day 1080); (2) WEL stress-period data persists: the well never switches off after the first season;
(3) travel time taken as simulation time instead of time since release; (4) seasonal volume (acre-ft per
Apr-Sep season) spread over 365 days instead of the 183 pumping days."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
res = {}
for name, kw in {"release_frequency_whole_run": dict(release="frequency_whole_run"),
                 "well_never_switched_off": dict(well_off=False),
                 "travel_time_from_sim_start": dict(tt_from="zero"),
                 "season_volume_over_365d": dict(vol_days=365.0)}.items():
    a, info = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "shift": {k: abs(a[k] - ref[k]) for k in a},
                 "rel_shift_time": abs(a["mean_travel_time_d"] - ref["mean_travel_time_d"]) / ref["mean_travel_time_d"]}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(json.dumps(res, indent=1))
