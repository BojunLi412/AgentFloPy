"""HTR01 verification: steady-state check (time stepping), chain mass balance (daughter SRC = yield x parent decay,
from the listing budgets), grid refinement (informational: the task fixes 15 m cells)."""
import json
import re
from pathlib import Path
import model as m

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
out = {"reference": ref}


def rate(ws, label, section):
    txt = (ws / "gwt.lst").read_text().split("MASS BUDGET FOR ENTIRE MODEL")[-1]
    lines = [ln for ln in txt.splitlines() if re.search(rf"\b{label}\s*=", ln)]
    return float(lines[0 if section == "in" else 1].split()[-2])


for parent, child, y in (("pce", "tce", m.MW["tce"] / m.MW["pce"]), ("tce", "dce", m.MW["dce"] / m.MW["tce"])):
    pw = HERE / "sim" / parent
    cw = HERE / "sim" / child
    dec = rate(pw, "DECAY-AQUEOUS", "out") + rate(pw, "DECAY-SORBED", "out")
    src = rate(cw, "SRC", "in")
    out[f"{parent}_decay_x_yield_g_per_d"] = dec * y
    out[f"{child}_src_g_per_d"] = src
for name, kw in {"nstp120": dict(nstp=120)}.items():
    a = m.run(HERE / f"verify_{name}", **kw)
    out[name] = {k: {"value": a[k], "rel_change": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
