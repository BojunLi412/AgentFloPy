"""XSA04 verification: unit-system independence, time/grid refinement, analytical outlet depth, creek mass balance."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import model as M

HERE = os.path.dirname(os.path.abspath(__file__))
root = os.path.join(HERE, "verify_runs")
out = {}
ref, ex = M.compute_answer(os.path.join(root, "ref"))
out["reference_ft_days"] = ref
out["SI_m_seconds"] = M.compute_answer(os.path.join(root, "si"), units=("m", "seconds"))[0]
out["ft_seconds"] = M.compute_answer(os.path.join(root, "fts"), units=("ft", "seconds"))[0]
out["dt_half_day"] = M.compute_answer(os.path.join(root, "dt2"), nstp=240)[0]
out["grid_refine3"] = M.compute_answer(os.path.join(root, "g3"), refine=3)[0]

# analytical normal depth at the outlet for the outflow, using MF6's composite (sub-section) conveyance
def composite_Q(d, n=M.P["n"], S=M.P["bed_slope"], b=M.P["xs_bottom"], z=2.0):
    a_b, p_b = b * d, b
    a_s, p_s = 0.5 * z * d * d, d * np.sqrt(1 + z * z)
    K = a_b * (a_b / p_b) ** (2 / 3) + 2 * a_s * (a_s / p_s) ** (2 / 3)
    return 1.48614 * K / n * np.sqrt(S)          # 3.28081**(1/3) = 1.48614
def whole_Q(d, n=M.P["n"], S=M.P["bed_slope"], b=M.P["xs_bottom"], z=2.0):
    A = (b + z * d) * d; Pw = b + 2 * d * np.sqrt(1 + z * z)
    return 1.48614 / n * A * (A / Pw) ** (2 / 3) * np.sqrt(S)
from scipy.optimize import brentq
qout = ex["qout_pump_day120"]
dn_comp = brentq(lambda d: composite_Q(d) - qout, 0.01, 5)
dn_whole = brentq(lambda d: whole_Q(d) - qout, 0.01, 5)
out["outlet_normal_depth_check"] = dict(Q_out_cfs=qout, normal_depth_composite_ft=dn_comp,
                                        normal_depth_single_section_ft=dn_whole,
                                        model_outlet_depth_ft=ref["depth_outlet_ft"])
# creek mass balance at day 120 (pumped run): inflow + gain - outflow - storage = 0
out["extra"] = ex
keys = list(ref.keys())
print(json.dumps(out, indent=1))
rel = {}
for case in ["SI_m_seconds", "ft_seconds", "dt_half_day", "grid_refine3"]:
    rel[case] = {k: (out[case][k] - ref[k]) / abs(ref[k]) for k in keys}
out["relative_change_vs_reference"] = rel
print(json.dumps(rel, indent=1))
with open(os.path.join(HERE, "verification.json"), "w") as f:
    json.dump(out, f, indent=1)
