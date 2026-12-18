"""ETR01 trap check: fixed-concentration (CNC) inlet instead of a flux-type feed."""
import json
from pathlib import Path
import model as m

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
out = {}
for name, kw in {"t1_cnc_dirichlet_inlet": {"inlet": "cnc"}}.items():
    a = m.run(HERE / "traps" / name, **kw)
    out[name] = {k: {"value": a[k], "rel_shift": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "traps" / "summary.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
