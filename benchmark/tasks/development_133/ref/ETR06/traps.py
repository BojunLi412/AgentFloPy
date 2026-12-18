"""ETR06 trap check: recharge left out of SSM (recharge enters at zero concentration)."""
import json
from pathlib import Path
import model as m

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
out = {}
for name, kw in {"t1_recharge_missing_from_ssm": {"rch_ssm": False}}.items():
    a, _, _ = m.run(HERE / "traps" / name, **kw)
    out[name] = {k: {"value": a[k], "rel_shift": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "traps" / "summary.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
