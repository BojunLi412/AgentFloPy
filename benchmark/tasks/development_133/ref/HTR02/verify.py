"""HTR02 verification: time-step refinement of the optimum and the no-pumping maximum; check that the
reported rate meets the limit and 0.98x the rate does not."""
import json
from pathlib import Path
import model as m

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
out = {"reference": ref}
q = ref["min_interception_rate_L_per_s"]
out["max_conc_at_1.00q_ug_per_L"] = 1000 * m.max_conc(HERE / "verify_q100", q * 86.4)
out["max_conc_at_0.98q_ug_per_L"] = 1000 * m.max_conc(HERE / "verify_q098", 0.98 * q * 86.4)
a = m.run(HERE / "verify_dt7.5", dt=7.5)
out["dt7.5"] = {k: {"value": a[k], "rel_change": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
