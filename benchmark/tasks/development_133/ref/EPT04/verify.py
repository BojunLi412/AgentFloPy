"""EPT04 verification: grid refinement (dx 20 -> 10 m) and the infinite-aquifer dividing streamline."""
import json, os, numpy as np
from scipy.optimize import brentq
from model import build_run, HERE, GPM, FT
ref = json.load(open(os.path.join(HERE, "answer.json")))["capture_fraction"]
Q = 82.5 * GPM; b = 15.0; q0 = 82.0 * FT * 6.0 / 2960.0
W = Q / (b * q0)
# dividing streamline at 1000 m upstream: y = W/2 (1 - theta/pi), theta = atan2(y, 1000)
y = brentq(lambda y: y - W / 2 * (1 - np.arctan2(y, 1000.0) / np.pi), 1e-6, W)
out = {"reference": ref, "capture_width_far_upstream_m": W, "half_width_at_release_line_m": y,
       "closed_form_fraction_infinite_aquifer": 2 * y / 1000.0}
a, info = build_run(os.path.join(HERE, "ws_verify_dx10"), dx=10.0)
out["dx10"] = {"answer": a["capture_fraction"], "abs_diff": abs(a["capture_fraction"] - ref)}
a, info = build_run(os.path.join(HERE, "ws_verify_400pts"), npart=400)
out["400_particles_dx20"] = {"answer": a["capture_fraction"], "abs_diff": abs(a["capture_fraction"] - ref)}
print(out)
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1, default=float)
