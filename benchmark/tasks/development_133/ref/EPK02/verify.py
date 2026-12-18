import json, os
from model import run, Q_CFS, W_FT, S_FT_PER_MI, N, FT
here = os.path.dirname(os.path.abspath(__file__))
q = Q_CFS * FT**3; w = W_FT * FT; s = S_FT_PER_MI / 5280
d = (q * N / (w * s**0.5)) ** 0.6
out = {"analytical": {"depth_gauge_m": d, "stage_gauge_m": 152.0 + d, "velocity_gauge_m_per_s": q / (w * d)},
       "reference": run(os.path.join(here, "verify_runs", "ref")),
       "dx100": run(os.path.join(here, "verify_runs", "dx100"), dx=100.0)}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
print(json.dumps(out, indent=1))
