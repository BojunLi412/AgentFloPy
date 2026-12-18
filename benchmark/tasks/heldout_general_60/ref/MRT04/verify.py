"""MRT04 verification: (1) alternative unit system -- same model run in mg/L with bulk density in kg/L
(S[mg/kg] = Kf*C[mg/L]^n used directly); answers x1000 must match; (2) dt refinement (7.5 d); (3) XT3D off (info)."""
import json, os, sys
import numpy as np
from model import run, RUNROOT, P, YR
here = os.path.dirname(os.path.abspath(__file__))
base = json.load(open(os.path.join(here, "answer.json")))
keys = [k for k in base if not k.startswith("_")]
which = sys.argv[1] if len(sys.argv) > 1 else "all"
out = {}
if which in ("all", "alt"):
    # model concentrations in mg/L; threshold 0.1 ug/L -> 1e-4 mg/L handled by rescaling the output
    import model as M
    a = M.run(os.path.join(RUNROOT, "run_mgL"), c_field=P["c_field"] / 1000.0, kf_model=P["kf_mg"],
              rhob=(1 - P["por"]) * P["rho_s"] / 1000.0, thresh_scale=1e-3)
    out["alt_units_mg_per_L"] = {"peak_atrazine_well_ug_per_L": a["peak_atrazine_well_ug_per_L"] * 1000.0,
                                 "time_well_exceeds_0p1_ug_per_L_yr": a["time_well_exceeds_0p1_ug_per_L_yr"]}
if which in ("all", "dt"):
    out["dt7.5"] = run(os.path.join(RUNROOT, "run_dt7.5"), dt=7.5)
if which in ("all", "xt3d"):
    out["xt3d_off"] = run(os.path.join(RUNROOT, "run_xt3doff"), xt3d=False)
for n in list(out):
    out["rel_diff_" + n] = {k: out[n][k] / base[k] - 1 for k in keys}
json.dump({"reference": base, **out}, open(os.path.join(here, f"verification_{which}.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
