"""MSW01 verification.
1. Mass balance: leakage from the CHF budget (FLW - CHD) vs the CHF-GWF exchange terms in the CHF and
   GWF listing files, and vs the GWF budget (recharge + leakage = CHD outflow).
2. Independent recomputation of every exchange flow from the saved stage and head:
   q = (Kbed/b) * L * P(depth_ups) * (stage - h), P = W + 2*depth for the rectangular section.
3. Manning check: in the upstream cell (no backwater) the stage gradient equals the friction slope.
4. Grid sensitivity: 25 m GWF cells and 25 m channel cells (grid is specified in the task text)."""
import json
import re
from pathlib import Path

import flopy
import numpy as np

import model as m
from swio import read_dv

here = Path(__file__).parent
ws = here / "run"
res = {"ref": json.loads((here / "answer.json").read_text())}


def lst_terms(path, name):
    txt = Path(path).read_text()
    blk = txt[txt.rfind("VOLUME BUDGET FOR ENTIRE MODEL"):]
    vals = re.findall(rf"{name}\s*=\s*([-\d.E+]+)\s+{name}\s*=\s*([-\d.E+]+)", blk)
    return [float(b) for a, b in vals]


res["chf_lst_FLOW-JA-FACE(in,out)"] = lst_terms(ws / "chf.lst", "FLOW-JA-FACE")
res["chf_lst_FLOW-JA-FACE-CHD(in,out)"] = lst_terms(ws / "chf.lst", "FLOW-JA-FACE-CHD")
res["gwf_lst_RCH(in,out)"] = lst_terms(ws / "gwf.lst", "RCH")
res["gwf_lst_CHD(in,out)"] = lst_terms(ws / "gwf.lst", "CHD")
g = res["gwf_lst_RCH(in,out)"]
c = res["gwf_lst_CHD(in,out)"]
res["gwf_balance_leak=CHDout-CHDin-RCH"] = c[1] - c[0] - g[0]

# recompute exchange flows
_, v = read_dv(ws / "chf.stg")
st = v[-1][2]
h = flopy.utils.HeadFile(str(ws / "gwf.hds")).get_data()[0]
xc = (np.arange(40) + 0.5) * m.DX
st = st[:40]
bot = m.Z0 + (m.Z1 - m.Z0) * xc / m.LX
hrow = h[m.ROW_CH - 1]
dups = np.maximum(st, hrow) - bot
q = (m.KBED / m.BBED) * m.DX * (m.WCH + 2 * dups) * (st - hrow)
res["recomputed_leakage_m3_per_d"] = float(q.sum())
# Manning check upstream: Q = (1/n) A R^(2/3) Sf^0.5 with Sf from stage difference of cells 1-2
d0 = st[0] - bot[0]
sf = (st[0] - st[1]) / m.DX
A, P = m.WCH * d0, m.WCH + 2 * d0
res["manning_Q_upstream_m3_per_s"] = float(86400 / 86400 * A * (A / P) ** (2 / 3) * sf ** 0.5 / m.N_MAN)
res["QIN_m3_per_s"] = m.QIN / 86400
# grid sensitivity
res["grid_25m"] = m.answer_from(m.build(here / "verify_dx25", dx=25.0))
(here / "verify.json").write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=2))
