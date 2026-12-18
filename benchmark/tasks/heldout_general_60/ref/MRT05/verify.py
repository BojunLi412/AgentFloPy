"""MRT05 verification: (1) time-step refinement (15 d), (2) XT3D off (info), (3) salt balance: the flow-weighted
drain TDS equals the DRN mass outflow rate in the GWT budget divided by the drain water outflow, and the
global salt budget closes (in - out - storage change)."""
import json, os, re, sys
import numpy as np
from model import run, RUNROOT, P
here = os.path.dirname(os.path.abspath(__file__))
base = json.load(open(os.path.join(here, "answer.json")))
keys = [k for k in base if not k.startswith("_")]
which = sys.argv[1] if len(sys.argv) > 1 else "all"
out = {}
if which in ("all", "dt"):
    out["dt15"] = run(os.path.join(RUNROOT, "run_dt15"), dt=15.0)
if which in ("all", "xt3d"):
    out["xt3d_off"] = run(os.path.join(RUNROOT, "run_xt3doff"), xt3d=False)
if which in ("all", "mb"):
    lst = open(os.path.join(RUNROOT, "run", "gwt.lst")).read()
    blk = lst[lst.rfind("MASS BUDGET FOR ENTIRE MODEL"):]
    def rate(name, side):
        sec = blk[:blk.find("TOTAL IN")] if side == "in" else blk[blk.find("TOTAL IN"):blk.find("TOTAL OUT")]
        m = re.findall(r"\s%s =\s+[-\d.E+]+\s+%s =\s+([-\d.E+]+)" % (name, name), sec)
        return float(m[0])
    names = ["STORAGE-AQUEOUS", "CHD", "RIV", "DRN", "RCH", "EVT"]
    mb = {n: (rate(n, "in"), rate(n, "out")) for n in names}
    cfw = mb["DRN"][1] / base["_diag"]["Q_drn"]
    out["mass_balance_25yr"] = {"rates_g_per_d_in_out": mb, "tds_drain_outflow_25yr_mg_per_L": cfw,
                                "rel_diff": cfw / base["tds_drain_outflow_25yr_mg_per_L"] - 1}
for n in list(out):
    if n in ("dt15", "xt3d_off"):
        out["rel_diff_" + n] = {k: out[n][k] / base[k] - 1 for k in keys}
out = {k: v for k, v in out.items() if v is not None}
json.dump({"reference": base, **out}, open(os.path.join(here, f"verification_{which}.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
