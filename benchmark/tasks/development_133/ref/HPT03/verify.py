"""HPT03 verification: time-step refinement (3x more steps per period); FMI is equivalent (not rerun);
release lattice is fixed by the task."""
import json, os
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
out = {"reference": ref}
for name, kw in {"steps_x3": dict(step_mult=3), "steps_x0.34(3,6,3)": dict(step_mult=1, nyears=6)}.items():
    pass
a, info = build_run(os.path.join(HERE, "ws_verify_steps_x3"), step_mult=3)
out["steps_x3"] = {"answer": a, "diff": {k: abs(a[k] - ref[k]) for k in a}}
a, info = build_run(os.path.join(HERE, "ws_verify_capture_any_entry"), capture="any")
out["capture_any_entry_of_cell(sensitivity)"] = {"answer": a, "diff": {k: abs(a[k] - ref[k]) for k in a}}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
