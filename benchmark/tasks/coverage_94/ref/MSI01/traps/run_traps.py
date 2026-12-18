"""MSI01 trap runs: one wrong setup per listed trap; shift of every key in units of its tolerance."""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from model import HERE, run  # noqa: E402

TOL = {"toe_year40_m": ("rel", 0.05), "toe_year50_m": ("rel", 0.05), "cl_mw_year50_mgL": ("rel", 0.10)}
ref = json.loads((HERE / "answer.json").read_text())
T = HERE / "traps"
traps = [
    ("trap1_density_units", "density slope of TDS (0.7143 kg/m3 per g/L = 7.143e-4 per mg/L) applied to chloride in mg/L "
     "instead of 25/19000 = 1.316e-3", dict(drhodc=0.7143e-3)),
    ("trap2_missing_ssm", "sea GHB not listed in SSM: water entering from the sea carries no chloride", dict(ssm_sea=False)),
    ("trap3_mf6_behavior", "GHB stage 0 m with the seawater chloride in an aux column whose name BUY does not match "
     "(no DENSITY aux): BUY silently treats the sea as a freshwater column", dict(sea="no_density")),
    ("trap4_solver_convergence", "IMS without closure criteria (MF6 defaults: head closure 1e-3 m, residual 0.1 m3/d): "
     "normal termination, but the flow budget is several per cent off", dict(tight=False)),
    ("trap4b_solver_convergence_variant", "IMS with complexity='COMPLEX' and nothing else (head closure 0.1 m)", dict(complexity="COMPLEX")),
    ("trap3b_mf6_behavior_variant", "equivalent freshwater heads entered as GHB stage together with DENSITY 1025 "
     "(double counting of the density correction)", dict(sea="efh_plus_density")),
]
for name, desc, opt in traps:
    a, d = run(T / "tmp", **opt)
    sh = {}
    for k in ref:
        v = a[k]
        sh[k] = "undefined (no 50 % contour: no wedge)" if (v is None or math.isnan(v)) else round((v - ref[k]) / (ref[k] * TOL[k][1]), 2)
    rec = {"trap": name, "wrong_setup": desc, "options": opt, "answer": {k: (None if math.isnan(v) else round(v, 3)) for k, v in a.items()},
           "reference": ref, "shift_in_units_of_tol": sh, "normal_termination": True, "diag": d}
    (T / f"{name}.json").write_text(json.dumps(rec, indent=1))
    print(json.dumps(rec), flush=True)
import shutil
shutil.rmtree(T / "tmp", ignore_errors=True)
