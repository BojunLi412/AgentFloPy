"""EPT03 verification: closed form t = pi n b r^2 / Q, plus finer/coarser Voronoi grids."""
import json, os, numpy as np
from model import build_run, HERE
Q = 12.0 * 86.4
t_an = np.pi * 0.25 * 15.0 * 100.0 ** 2 / Q
ref = json.load(open(os.path.join(HERE, "answer.json")))["mean_travel_time_d"]
out = {"closed_form_d": t_an, "reference_d": ref, "rel_diff_closed_form": abs(ref - t_an) / t_an}
for name, kw in {"fine": dict(a_in=0.25, a_mid=5.0, a_out=100.0), "coarse": dict(a_in=4.0, a_mid=60.0, a_out=600.0)}.items():
    a, info = build_run(os.path.join(HERE, "ws_verify_" + name), **kw)
    out[name] = {"answer": a["mean_travel_time_d"], "ncpl": info["ncpl"], "rel_diff": abs(a["mean_travel_time_d"] - ref) / ref}
print(out)
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1, default=float)
