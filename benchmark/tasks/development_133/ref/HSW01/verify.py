"""HSW01 verification: (1) time-step refinement 0.02 d -> 0.01 d; (2) grid sensitivity 100 m -> 50 m
(grid is specified in the task); (3) volume balance: net channel->aquifer volume from the CHF budget
(FLW - CHD + storage release, step-integrated) vs cumulative exchange terms in the GWF listing file
(minus the 1-day steady spin-up)."""
import json, re
from pathlib import Path
import numpy as np
import model as m
here = Path(__file__).parent
res = {"ref": json.loads((here / "answer.json").read_text())}
res["dt0.01d"] = m.answer_from(m.build(here / "verify_dt001", dt=0.01))
res["dx50m"] = m.answer_from(m.build(here / "verify_dx50", dx=50.0))
o = m.build(here / "verify_base")
txt = (here / "verify_base" / "gwf.lst").read_text()
blks = [b for b in txt.split("VOLUME BUDGET FOR ENTIRE MODEL")[1:]]
def fja(b):
    v = re.findall(r"FLOW-JA-FACE\s*=\s*([-\d.E+]+)\s+FLOW-JA-FACE\s*=\s*([-\d.E+]+)\s+CHF-GWF", b)
    return float(v[0][0]) - float(v[1][0]), float(v[0][1]) - float(v[1][1])   # cum net in, rate net in
cum_end, _ = fja(blks[-1])
cum_p1, rate_p1 = fja(blks[0])
res["gwf_lst_cum_net_exchange_into_aquifer_0_11d_m3"] = cum_end
res["gwf_lst_spinup_period_volume_m3"] = cum_p1
res["gwf_lst_net_exchange_0_10d_m3"] = cum_end - cum_p1
res["answer_from_chf_budget_m3"] = m.answer_from(o)["net_channel_to_aquifer_volume_0_10d_m3"]
(here / "verify.json").write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=2))
