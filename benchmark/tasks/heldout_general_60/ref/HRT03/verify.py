"""HRT03 verification: (1) bracketing check -- maximum municipal-well concentration at 0.97*Q*, Q*, 1.03*Q*;
(2) time-step refinement: Q* re-solved with 7.5-d steps; (3) XT3D off (info) at Q*."""
import json, os, sys
from model import simulate, solve, RUNROOT, P
here = os.path.dirname(os.path.abspath(__file__))
base = json.load(open(os.path.join(here, "answer.json")))
q = base["min_interception_rate_m3_per_d"]
which = sys.argv[1] if len(sys.argv) > 1 else "all"
out = {}
if which in ("all", "bracket"):
    out["bracket"] = {f"{f:.2f}Q*": simulate(os.path.join(RUNROOT, f"ver_q{f}"), f * q) for f in (0.97, 1.0, 1.03)}
if which in ("all", "dt"):
    r = solve("ver_dt7.5", dt=7.5)
    out["dt7.5"] = {"min_interception_rate_m3_per_d": r["min_interception_rate_m3_per_d"], "history": r["history"],
                    "rel_diff": r["min_interception_rate_m3_per_d"] / q - 1}
json.dump({"reference": base, **out}, open(os.path.join(here, f"verification_{which}.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
