"""HSW03 verification: (1) time-step refinement 5 s -> 2.5 s and 1 s; (2) mesh refinement 10 m -> 5 m
squares (mesh is specified in the task; reported for information); (3) volume balance from the listing
file (rain = inlet outflow + surface storage remaining); (4) inlet rating check: at every saved step the
CDB outflow equals sqrt(g) * 0.6 m * depth^1.5 (wide-channel critical flow)."""
import json, re
from pathlib import Path
import numpy as np
import flopy
import model as m
here = Path(__file__).parent
res = {"ref": json.loads((here / "answer.json").read_text())}
res["dt2.5s"] = m.answer_from(m.build(here / "verify_dt2.5", dt=2.5))
res["dt1s"] = m.answer_from(m.build(here / "verify_dt1", dt=1.0))
res["mesh5m"] = m.answer_from(m.build(here / "verify_h5", h=5.0))
o = m.build(here / "verify_base")
blk = (here / "verify_base" / "olf.lst").read_text()
blk = blk[blk.rfind("VOLUME BUDGET FOR ENTIRE MODEL"):]
for nm in ("PCP", "CDB", "STO"):
    res[f"cum_{nm}_in,out_m3"] = [float(x) for x in re.findall(rf"\b{nm}\s*=\s*([-\d.E+]+)\s+{nm}\s*=", blk)]
res["rain_volume_analytic_m3"] = sum(d * r / 1000 / 3600 for d, r in m.BLOCKS) * m.LX * m.LY
cb = flopy.utils.CellBudgetFile(str(here / "verify_base" / "olf.bud"), precision="double")
q = np.array([-r["q"].sum() for r in cb.get_data(text="CDB")])
qr = np.sqrt(9.81) * m.W_INLET * np.clip(o["d"], 0, None) ** 1.5
res["max_abs_diff_cdb_vs_rating_m3_per_s"] = float(np.max(np.abs(q - qr)))
res["peak_inlet_flow_m3_per_s"] = float(q.max())
(here / "verify.json").write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=2))
