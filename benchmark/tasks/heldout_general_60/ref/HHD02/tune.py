import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m
import numpy as np
qw = float(sys.argv[1]); xw = float(sys.argv[2])
m.QW = qw; m.WELL_XY = (xw, 625.0)
r = m.build(os.path.join(m.WSROOT, f"tune_{qw}_{xw}"))
s = m.summarize(r)
# pre-pumping toe (bottom layer) along the well row is not stored; report final bottom-layer conc along row
cf = r["c_final"]
s["final_bottom_row_conc"] = [round(float(v), 2) for v in cf[-1, 12, :]]
s["final_top_row_conc"] = [round(float(v), 2) for v in cf[0, 12, :]]
s["cw_series_yr"] = [[round(float(t / m.YR), 2), round(float(c * 1000), 1)] for t, c in zip(r["t"][::36], r["cw"][::36]) if t > 0]
os.makedirs(os.path.join(HERE, "tuning"), exist_ok=True)
json.dump(s, open(os.path.join(HERE, "tuning", f"tune_{qw}_{xw}.json"), "w"), indent=1)
print(s)
