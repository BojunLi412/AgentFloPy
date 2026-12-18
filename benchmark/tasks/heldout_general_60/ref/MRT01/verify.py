"""MRT01 verification: (1) time-step refinement (dt 5 d), (2) XT3D off (info), (3) chloride mass balance:
at 15 yr the GWT budget is near steady, and the well concentration equals
(CHD + RIV + RCH mass inflow - RIV mass outflow - storage change) / Q_well."""
import json, os, re, sys
import numpy as np
from model import run, RUNROOT, P
here = os.path.dirname(os.path.abspath(__file__))
base = json.load(open(os.path.join(here, "answer.json")))
keys = [k for k in base if not k.startswith("_")]
which = sys.argv[1] if len(sys.argv) > 1 else "all"
out = {}
if which in ("all", "dt"):
    out["dt5"] = run(os.path.join(RUNROOT, "run_dt5"), dt=5.0)
if which in ("all", "xt3d"):
    out["xt3d_off"] = run(os.path.join(RUNROOT, "run_xt3doff"), xt3d=False)
if which in ("all", "mb"):
    lst = open(os.path.join(RUNROOT, "run", "gwt.lst")).read()
    blk = lst[lst.rfind("MASS BUDGET FOR ENTIRE MODEL"):]
    def rate(name, side):
        sec = blk[:blk.find("TOTAL IN")] if side == "in" else blk[blk.find("TOTAL IN"):blk.find("TOTAL OUT")]
        m = re.findall(r"%s =\s+[-\d.E+]+\s+%s =\s+([-\d.E+]+)" % (name, name), sec)
        return float(m[0])
    mb = {n: (rate(n, "in"), rate(n, "out")) for n in ["STORAGE-AQUEOUS", "RIV", "RCH", "CHD", "WEL"]}
    cw = (mb["CHD"][0] + mb["RIV"][0] + mb["RCH"][0] - mb["RIV"][1] + mb["STORAGE-AQUEOUS"][0] - mb["STORAGE-AQUEOUS"][1]) / P["q_well"]
    out["mass_balance_15yr"] = {"rates_g_per_d_in_out": mb, "chloride_well_15yr_mg_per_L": cw}
for n in list(out):
    if n == "mass_balance_15yr":
        out["rel_diff_mass_balance"] = cw / base["chloride_well_15yr_mg_per_L"] - 1
    else:
        out["rel_diff_" + n] = {k: out[n][k] / base[k] - 1 for k in keys}
json.dump({"reference": base, **out}, open(os.path.join(here, f"verification_{which}.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
