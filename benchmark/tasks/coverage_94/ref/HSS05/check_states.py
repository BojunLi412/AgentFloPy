"""HSS05: states of the reference run at every time step (heads of all cells) -> added to verify.json."""
import json, sys
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/HSS05")
from pathlib import Path
import flopy
from common import REF, DRAFT, clean_binaries
import model
a = model.solve({"save_all_heads": True, "name": "v_states"})
h = flopy.utils.HeadFile(Path(a["_ws"]) / "levee.hds").get_alldata()
ref = json.loads((REF / "HSS05" / "answer.json").read_text())
assert all(abs(a[k] - ref[k]) < 1e-9 * max(1, abs(ref[k])) for k in model.KEYS)
v = json.loads((REF / "HSS05" / "verify.json").read_text())
v["reference_run"]["head_range_all_cells_all_steps_ft"] = [float(h.min()), float(h.max())]
v["reference_run"]["n_saved_steps"] = int(h.shape[0])
(REF / "HSS05" / "verify.json").write_text(json.dumps(v, indent=1, default=float))
print(v["reference_run"]["head_range_all_cells_all_steps_ft"], h.shape)
clean_binaries(DRAFT / "scratch" / "HSS05")
