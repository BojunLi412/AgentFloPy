"""MTR03 verification: time-step and grid refinement; mass check of the initial mobile+immobile TCE mass."""
import json
from pathlib import Path
import model as m

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
out = {"reference": ref}
for name, kw in {"dt5": dict(dt=5.0), "d5m": dict(d=5.0), "dt20": dict(dt=20.0)}.items():
    a = m.run(HERE / f"verify_{name}", **kw)
    out[name] = {k: {"value": a[k], "rel_change": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
