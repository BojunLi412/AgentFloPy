"""MTR04 verification: time-step and grid refinement; mass balance of the blend from the GWT budget
(SSM WEL mass out / WEL water out)."""
import json
from pathlib import Path
import numpy as np
import flopy
import model as m

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
out = {"reference": ref}
# budget-based blend from the reference run
sim = HERE / "sim"
wb = flopy.utils.CellBudgetFile(sim / "gwf.cbc")
q = wb.get_data(text="WEL")[-1]["q"]
c = flopy.utils.HeadFile(sim / "gwt.ucn", text="CONCENTRATION").get_data()
nodes = wb.get_data(text="WEL")[-1]["node"] - 1
cflat = c.ravel()
out["budget_blend_check"] = float(np.sum(q * cflat[nodes]) / np.sum(q))
lst = (sim / "gwt.lst").read_text().split("MASS BUDGET FOR ENTIRE MODEL")[-1]
import re
wel_mass_out = float(re.findall(r"WEL =\s+([0-9.E+-]+)", lst)[-1])
wel_q = float(-np.sum(q))
out["gwt_listing_blend_check"] = wel_mass_out / wel_q
for name, kw in {"dt5": dict(dt=5.0), "dt20": dict(dt=20.0), "d10m": dict(d=10.0)}.items():
    a = m.run(HERE / f"verify_{name}", **kw)
    out[name] = {k: {"value": a[k], "rel_change": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
