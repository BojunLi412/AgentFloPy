"""HRT05 verification: (1) time-step refinement (15 d); (2) lake sulfate mass balance from the LKT budget:
M(30 yr) = V*C0 + sum over steps of (groundwater inflow + rainfall + runoff mass - outflows)*dt must equal
V*C(30 yr) (lake volume constant because flow is steady)."""
import json, os, sys
import numpy as np
import pandas as pd
from model import run, RUNROOT, P, YR
here = os.path.dirname(os.path.abspath(__file__))
base = json.load(open(os.path.join(here, "answer.json")))
keys = [k for k in base if not k.startswith("_")]
which = sys.argv[1] if len(sys.argv) > 1 else "all"
out = {}
if which in ("all", "dt"):
    a = run(os.path.join(RUNROOT, "run_dt15"), dt=15.0); a.pop("_diag")
    out["dt15"] = a
    out["rel_diff_dt15"] = {k: a[k] / base[k] - 1 for k in keys}
if which in ("all", "mb"):
    ws = os.path.join(RUNROOT, "run")
    b = pd.read_csv(os.path.join(ws, "lkt.bud.csv"))
    t = b["time"].values; dt = np.diff(np.concatenate([[0.0], t]))
    cols = [c for c in b.columns if c not in ("time",) and not c.startswith("PERCENT")]
    inn = [c for c in cols if c.endswith("_IN") and "STORAGE" not in c.upper() and "TOTAL" not in c.upper()]
    outc = [c for c in cols if c.endswith("_OUT") and "STORAGE" not in c.upper() and "TOTAL" not in c.upper()]
    net = (b[inn].sum(axis=1) - b[outc].sum(axis=1)).values
    stage = base["_diag"]["stage"]
    area = (P["pit"][1] - P["pit"][0]) * (P["pit"][3] - P["pit"][2]) * P["dx"] ** 2
    vol = area * (stage - P["botm"][1])
    m30 = vol * P["c_lake0"] + float(np.sum(net * dt))
    out["mass_balance"] = {"budget_columns_in": inn, "budget_columns_out": outc, "lake_volume_m3": vol,
                           "lake_sulfate_30yr_from_budget_mg_per_L": m30 / vol,
                           "rel_diff": (m30 / vol) / base["lake_sulfate_30yr_mg_per_L"] - 1}
json.dump({"reference": {k: base[k] for k in keys}, **out}, open(os.path.join(here, f"verification_{which}.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
