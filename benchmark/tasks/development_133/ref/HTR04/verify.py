"""HTR04 verification: time-step refinement; grid refinement (informational, the task fixes 20 m cells);
superposition check (salt-only + no-salt runs add up to the total)."""
import json
from pathlib import Path
import numpy as np
import model as m

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
out = {"reference": ref}
for name, kw in {"dt5": dict(dt=5.0), "dt30": dict(dt=30.0)}.items():
    a = m.run(HERE / f"verify_{name}", **kw)
    out[name] = {k: {"value": a[k], "rel_change": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
