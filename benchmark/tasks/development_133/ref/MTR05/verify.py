"""MTR05 verification: steady-state check (more/longer steps), nitrogen mass balance from the budgets, grid
refinement (informational: the task fixes 10 m cells)."""
import json
from pathlib import Path
import numpy as np
import flopy
import model as m

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
out = {"reference": ref}


def totals(ws):
    cb = flopy.utils.CellBudgetFile(ws / "gwt.cbc")
    res = {}
    for name in cb.get_unique_record_names():
        n = name.decode().strip()
        d = cb.get_data(text=n)[-1]
        if isinstance(d, np.recarray) or (hasattr(d, "dtype") and d.dtype.names):
            if n == "FLOW-JA-FACE":
                continue
            res[n] = float(np.sum(d["q"]))
        else:
            res[n] = float(np.sum(d))
    return res


nh4 = totals(HERE / "sim" / "nh4")
no3 = totals(HERE / "sim" / "no3")
out["nh4_budget_g_per_d"] = nh4
out["no3_budget_g_per_d"] = no3
# nitrogen balance: NH4 decayed (as N) must equal NO3 produced by SRC (as N)
dec = -nh4.get("DECAY-AQUEOUS", 0.0)
src = no3.get("SRC", 0.0)
out["nh4_decayed_as_N_g_per_d"] = dec * 14.007 / m.MW_NH4
out["no3_src_as_N_g_per_d"] = src * 14.007 / m.MW_NO3
for name, kw in {"nstp200": dict(nstp=200), "d5m_informational": dict(d=5.0)}.items():
    a = m.run(HERE / f"verify_{name}", **kw)
    out[name] = {k: {"value": a[k], "rel_change": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
