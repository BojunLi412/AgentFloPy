"""HPK01 verification: Thiem/Peaceman well-bore check, weir closed form for the lake stage, and global budget closure."""
import json, os, re
import numpy as np
from model import run, P, GPM, CFS
here = os.path.dirname(os.path.abspath(__file__))
ref = run(os.path.join(here, "run"))
ws = os.path.join(here, "run")
import flopy
# Thiem with MF6 THIEM effective radius 0.14*sqrt(dx^2+dy^2) and saturated thickness of layer 2
Q = P["maw_gpm"] * GPM
b = ref["_cell_head"] - P["b2"]
re_ = 0.14 * np.sqrt(2) * P["cell"]
rw = P["maw_diam_in"] * 0.0254 / 2
hw_thiem = ref["_cell_head"] - Q / (2 * np.pi * P["k2"] * b) * np.log(re_ / rw)
# weir: outflow from lake budget -> H
lb = flopy.utils.CellBudgetFile(os.path.join(ws, "valley.lak.cbc"))
qout = -lb.get_data(text="TO-MVR")[-1]["q"].sum() / 86400.0
H = (qout / (2 / 3 * 0.61 * np.sqrt(2 * 9.80665) * P["crest_len"])) ** (2 / 3)
lst = open(os.path.join(ws, "valley.lst")).read()
disc = re.findall(r"PERCENT DISCREPANCY =\s+([-\d.E+]+)", lst)
out = {"reference": ref, "wellbore_thiem_m": hw_thiem, "stage_from_weir_eq_m": P["crest"] + H,
       "weir_outflow_cfs": qout * 86400 / CFS, "gwf_percent_discrepancy": disc}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
print(out)
