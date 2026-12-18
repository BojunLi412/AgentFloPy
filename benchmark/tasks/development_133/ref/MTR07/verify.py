"""MTR07 verification: time-step and grid refinement (vertical and horizontal)."""
import json
from pathlib import Path
import model as m

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
out = {"reference": ref}
for name, kw in {"dt5": dict(dt=5.0), "dt30": dict(dt=30.0), "dz_half": dict(fac=2), "dx1": dict(dx=1.0)}.items():
    a = m.run(HERE / f"verify_{name}", **kw)
    out[name] = {k: {"value": a[k], "rel_change": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
