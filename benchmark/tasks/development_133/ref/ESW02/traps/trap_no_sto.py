"""Trap 1: OLF built without a STO package -> every time step is steady state."""
import json, sys
from pathlib import Path
here = Path(__file__).parent
sys.path.insert(0, str(here.parent))
from model import build, RAIN, L
import numpy as np
ref = json.loads((here.parent / "answer.json").read_text())
t, q = build(here / "T1_no_sto", sto=False)
q5 = float(np.interp(300.0, t, q) * 1000)
t90 = float(t[np.argmax(q >= 0.9 * RAIN * L)] / 60)
out = {"q_out_5min_L_per_s_per_m": {"trap": q5, "ref": ref["q_out_5min_L_per_s_per_m"]},
       "time_to_90pct_equilibrium_min": {"trap": t90, "ref": ref["time_to_90pct_equilibrium_min"]}}
for k in out: out[k]["rel_shift"] = (out[k]["trap"] - out[k]["ref"]) / out[k]["ref"]
(here / "T1_no_sto.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
