"""HPT01 verification: capture fraction just above/below q_min (bracket), q_min with the standard (non-Newton)
formulation, and q_min with a denser 20x40 particle lattice (sensitivity only)."""
import json, os
from model import capture, qmin, HERE
q = json.load(open(os.path.join(HERE, "answer.json")))["q_min_m3_per_d"]
out = {"q_min": q,
       "capture_at_1.01q": capture(os.path.join(HERE, "ws_v"), 1.01 * q),
       "capture_at_0.99q": capture(os.path.join(HERE, "ws_v"), 0.99 * q),
       "capture_at_0.97q": capture(os.path.join(HERE, "ws_v"), 0.97 * q)}
q2, _ = qmin(os.path.join(HERE, "ws_v"), newton=False)
out["q_min_no_newton"] = q2
out["rel_diff_no_newton"] = abs(q2 - q) / q
q3, _ = qmin(os.path.join(HERE, "ws_v"), nx=20, ny=40)
out["q_min_lattice_20x40"] = q3
out["rel_diff_lattice"] = abs(q3 - q) / q
print(out)
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
