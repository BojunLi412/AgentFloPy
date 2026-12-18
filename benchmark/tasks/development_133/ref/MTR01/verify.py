"""MTR01 verification: time-step and grid refinement (horizontal and vertical); ATV ambiguity check."""
import json
from pathlib import Path
import model as m

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
runs = {"dt5": dict(dt=5.0), "dx2.5": dict(dx=2.5), "dz0.5": dict(nlay_fac=2), "dt20": dict(dt=20.0),
        "atv_0.01_instead_of_0.5": dict(atv=m.ATV_)}
out = {"reference": ref}
for name, kw in runs.items():
    a = m.run(HERE / f"verify_{name}", **kw)
    out[name] = {k: {"value": a[k], "rel_change": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
