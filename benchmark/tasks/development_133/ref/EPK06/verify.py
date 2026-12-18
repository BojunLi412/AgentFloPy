import json, os, numpy as np
from model import run, LX, LY, R_INYR, IN, K_FTD, FT
here = os.path.dirname(os.path.abspath(__file__))
ref = run(os.path.join(here, "verify_runs", "ref"))
fine = run(os.path.join(here, "verify_runs", "dx25"), dx=25.0)
R = R_INYR * IN / 365.25; K = K_FTD * FT
hs = ref["_stream_cell_head_mid"]; L = LX - 25.0; x = LX - 50.0  # distances from stream-cell centre
h_dup = float(np.sqrt(hs**2 + R / K * (2 * L * x - x**2)))
out = {"reference": ref, "dx25": fine,
       "mass_balance_outlet_m3_s": ref["_qin_m3_s"] + ref["_recharge_m3_s"],
       "dupuit_head_east_mid_m": h_dup}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
print(json.dumps(out, indent=1))
