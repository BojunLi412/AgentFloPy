"""ETR02 trap check: Kd left in mL/g (=L/kg) while bulk density is in kg/m3."""
import json
from pathlib import Path
import model as m

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
out = {}
for name, kw in {"t1_kd_not_converted": {"kd_m3_per_kg": m.KOC * m.FOC}}.items():
    a = m.run(HERE / "traps" / name, **kw)
    out[name] = {k: {"value": a[k], "rel_shift": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "traps" / "summary.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
