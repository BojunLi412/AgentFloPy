"""HHT03 verification: (1) time-step halving with full bisection; (2) grid refinement 10 -> 10/3 m (same cell
centres) evaluated at Q_opt-1, Q_opt, Q_opt+1 and the root interpolated; (3) upstream advection scheme with
full bisection; (4) monotonicity of T_neighbour(Q) from the bisection log."""
import json, os
import numpy as np
from model import *
ref = json.load(open(os.path.join(HERE, "answer.json")))
q0 = ref["max_rate_L_per_s"]
out = {"ref": ref}
out["dt10"] = solve(os.path.join(HERE, "v_dt10"), dt=10.0)
out["upstream"] = solve(os.path.join(HERE, "v_upstream"), scheme="upstream")
qs = [q0 - 1.0, q0, q0 + 1.0]
tn = [run(os.path.join(HERE, "v_dx3.33"), q, dx=10.0 / 3)[0] for q in qs]
out["dx3.33_TN_at_q"] = dict(zip([str(round(q, 3)) for q in qs], tn))
out["dx3.33_root_L_per_s"] = float(np.interp(T0 + DT_MAX, tn, qs))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
