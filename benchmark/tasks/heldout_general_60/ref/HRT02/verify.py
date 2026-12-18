"""HRT02 verification: (1) time-step refinement (15 d); (2) alternative extraction of the flow-weighted pumped
concentration from the MAW connection flows and the cell concentrations of the two screened cells
(sum q_i c_i / sum q_i), compared with the MWT well concentration; (3) XT3D off (info)."""
import json, os, sys
from model import run, RUNROOT, P
here = os.path.dirname(os.path.abspath(__file__))
base = json.load(open(os.path.join(here, "answer.json")))
keys = [k for k in base if not k.startswith("_")]
which = sys.argv[1] if len(sys.argv) > 1 else "all"
out = {}
if which in ("all", "dt"):
    a = run(os.path.join(RUNROOT, "run_dt15"), dt=15.0)
    out["dt15"] = {k: a[k] for k in keys}
    out["rel_diff_dt15"] = {k: a[k] / base[k] - 1 for k in keys}
if which in ("all", "xt3d"):
    a = run(os.path.join(RUNROOT, "run_xt3doff"), xt3d=False)
    out["xt3d_off"] = {k: a[k] for k in keys}
    out["rel_diff_xt3d_off"] = {k: a[k] / base[k] - 1 for k in keys}
if which in ("all", "fw"):
    d = base["_diag"]
    out["flow_weighted_from_cells_15yr"] = {"value": d["fw_from_cells_15yr"], "q_layer1_m3d": d["q_layer1"], "q_layer3_m3d": d["q_layer3"],
                                            "rel_diff_vs_mwt": d["fw_from_cells_15yr"] / base["no3N_pumped_15yr_mg_per_L"] - 1}
json.dump({"reference": {k: base[k] for k in keys}, **out}, open(os.path.join(here, f"verification_{which}.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
