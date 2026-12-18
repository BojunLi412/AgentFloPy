"""MRT03 verification: time-step refinement (7.5 d), XT3D off (info), and vertical refinement
(0.5-m layers; shallow = mean of the two 0.5-m layers spanning 1-2 m depth, deep = mean of those spanning 7-8 m)."""
import json, os, sys
import numpy as np
from model import run, RUNROOT, P
here = os.path.dirname(os.path.abspath(__file__))
base = json.load(open(os.path.join(here, "answer.json")))
which = sys.argv[1] if len(sys.argv) > 1 else "all"
out = {}
if which in ("all", "dt"):
    out["dt7.5"] = run(os.path.join(RUNROOT, "run_dt7.5"), dt=7.5)
if which in ("all", "xt3d"):
    out["xt3d_off"] = run(os.path.join(RUNROOT, "run_xt3doff"), xt3d=False)
if which in ("all", "vref"):
    kf = []
    for k in P["k_ft"]:
        kf += [k, k]
    obs = {"s1": (2, 15, 40), "s2": (3, 15, 40), "d1": (14, 15, 40), "d2": (15, 15, 40)}
    r = run(os.path.join(RUNROOT, "run_vref"), nlay=40, dz=0.5, k_ft=tuple(kf), src_lays=(0, 8), obs=obs, xt3d=False)
    out["vertical_refined_0.5m"] = {"tce_shallow_1to2m_12yr_ug_per_L": 0.5 * (r["s1"] + r["s2"]),
                                    "tce_deep_7to8m_12yr_ug_per_L": 0.5 * (r["d1"] + r["d2"])}
for n in list(out):
    out["rel_diff_" + n] = {k: out[n][k] / base[k] - 1 for k in base}
fn = os.path.join(here, f"verification_{which}.json")
json.dump({"reference": base, **out}, open(fn, "w"), indent=1)
print(json.dumps(out, indent=1))
