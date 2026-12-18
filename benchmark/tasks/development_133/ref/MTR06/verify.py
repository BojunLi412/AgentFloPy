"""MTR06 verification: steady-state check (time stepping), grid refinement (informational: the task fixes
25 m cells), and an advective mixing bound."""
import json
from pathlib import Path
import model as m

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
out = {"reference": ref}
for name, kw in {"nstp600": dict(nstp=600), "nstp150": dict(nstp=150),
                 "d12.5_informational": dict(d=12.5, nstp=300)}.items():
    a = m.run(HERE / f"verify_{name}", **kw)
    out[name] = {k: {"value": a[k], "rel_change": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
