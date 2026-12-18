"""ETR04 trap check: one time step per stress period (MF6 default NSTP = 1)."""
import json
from pathlib import Path
import model as m

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
out = {}
for name, kw in {"t1_one_step_per_period": {"nstp": (1, 1)}}.items():
    a, _, _ = m.run(HERE / "traps" / name, **kw)
    out[name] = {k: {"value": a[k], "shift": a[k] - ref[k], "rel_shift": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "traps" / "summary.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
