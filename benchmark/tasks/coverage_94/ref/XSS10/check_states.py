"""XSS10: states of the reference run at every time step (heads of all active cells of both models) -> verify.json."""
import json, sys
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/XSS10")
from pathlib import Path
import flopy
from common import REF, DRAFT, clean_binaries
import model
a = model.solve({"save_all_heads": True, "name": "v_states"})
ref = json.loads((REF / "XSS10" / "answer.json").read_text())
assert all((a[k] is None and ref[k] is None) or abs(a[k] - ref[k]) < 1e-9 * abs(ref[k]) for k in model.KEYS)
v = json.loads((REF / "XSS10" / "verify.json").read_text())
for nm in ("valley", "dam"):
    h = flopy.utils.HeadFile(Path(a["_ws"]) / f"{nm}.hds").get_alldata()
    n = h.shape[0]
    h = h[h < 1e29]
    v["reference_run"][f"head_range_{nm}_m"] = [float(h.min()), float(h.max())]
    v["reference_run"]["n_saved_steps"] = int(n)
(REF / "XSS10" / "verify.json").write_text(json.dumps(v, indent=1, default=float))
print(v["reference_run"]["head_range_valley_m"], v["reference_run"]["head_range_dam_m"], n)
clean_binaries(DRAFT / "scratch" / "XSS10")
