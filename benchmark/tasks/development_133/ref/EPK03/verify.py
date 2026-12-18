"""EPK03 verification: closed-form steady water balance Qin + (P-E)A = (2/3) Cd b sqrt(2g) H^1.5, plus grid check and trap run."""
import json, os
import numpy as np
from scipy.optimize import brentq
from model import run, P, CFS

here = os.path.dirname(os.path.abspath(__file__))
A = P["L"] * P["W"]
qnet = P["qin_cfs"] * CFS + (P["rain_in_yr"] - P["evap_in_yr"]) * 0.0254 / (365.25 * 86400) * A   # m3/s
c = 2.0 / 3.0 * 0.61 * np.sqrt(2 * 9.80665) * P["crest_len_ft"] * 0.3048
H = (qnet / c) ** (2.0 / 3.0)
ana = {"reservoir_stage_m": P["crest"] + H, "weir_outflow_L_per_s": qnet * 1000}
ref = json.load(open(os.path.join(here, "answer.json")))
alt = run(os.path.join(here, "verify_cell20"), cell=20.0)
trap = run(os.path.join(here, "traps", "no_time_conversion"), trap="no_time_conversion")
out = {"analytical": ana, "reference": ref, "cell20": alt, "trap_no_time_conversion": trap}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
print(json.dumps(out, indent=2))
