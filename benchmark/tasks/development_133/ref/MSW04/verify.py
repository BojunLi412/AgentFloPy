"""MSW04 verification: time-step refinement (2 s reference vs 1, 5, 10 s; first-order Richardson
extrapolation to dt -> 0), grid refinement 20 m -> 10 m (grid is specified in the task), and a volume balance (rain = outflow + surface storage remaining at 120 min)."""
import json, re
from pathlib import Path
import numpy as np
import model as m
here = Path(__file__).parent
res = {"ref": json.loads((here / "answer.json").read_text())}
from concurrent.futures import ProcessPoolExecutor
def f(a):
    tag, kw = a
    return tag, m.answer_from(m.build(here / f"verify_{tag}", **kw))
runs = {"dt1s": dict(dt=1.0), "dt5s": dict(dt=5.0), "dt10s": dict(dt=10.0), "dx10m_dt2s": dict(dxp=10.0, dy=10.0)}
with ProcessPoolExecutor(4) as ex:
    for tag, a in ex.map(f, runs.items()):
        res[tag] = a
r1, r2 = res["dt1s"]["peak_discharge_m3_per_s"], res["ref"]["peak_discharge_m3_per_s"]
res["richardson_dt0_peak_m3_per_s"] = r1 + (r1 - r2) * 1.0 / (2.0 - 1.0)
txt = (here / "run" / "olf.lst").read_text()
blk = txt[txt.rfind("VOLUME BUDGET FOR ENTIRE MODEL"):]
def term(name):
    return [float(x) for x in re.findall(rf"\b{name}\s*=\s*([-\d.E+]+)\s+{name}\s*=", blk)]
res["cum_PCP_in,out_m3"] = term("PCP")
res["cum_ZDG_in,out_m3"] = term("ZDG")
res["cum_STO_in,out_m3"] = term("STO")
res["rain_volume_analytic_m3"] = m.RAIN * m.T_RAIN * (2 * m.LP + m.WCH) * m.LY
(here / "verify.json").write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=2))
