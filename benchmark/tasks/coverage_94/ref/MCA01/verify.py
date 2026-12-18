"""MCA01 verification: uniqueness (multi-start + Nelder-Mead), optimiser spread, solver closure, grid refinement,
water balance of the graded flow. Writes verification.json."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402
from calib_util import clean_binaries  # noqa: E402

KEYS = ["phi_min", "k_sand_m_per_d", "k_gravel_m_per_d", "recharge_mm_per_yr", "head_b08_pred_m", "river_gain_pred_L_per_s"]
out = {}
ref, extra = M.solve(tag="v_ref")
out["reference"] = ref
out["identifiability"] = extra["ident"]

# 1. multi-start: 6 further starting points (corners and interior of the bounds), least squares
starts = [[1.5, 150.0, 60.0], [45.0, 6.0, 450.0], [2.0, 8.0, 480.0], [40.0, 180.0, 70.0], [20.0, 60.0, 300.0],
          [3.0, 100.0, 120.0]]
runs = []
for i, s in enumerate(starts):
    a, _ = M.solve(start=s, tag=f"v_ms{i}")
    runs.append({"start": s, **a})
# 2. a different optimiser (Nelder-Mead simplex) from the stated start
nm, ex = M.solve(method="nm", tag="v_nm")
runs.append({"start": "stated, Nelder-Mead", **nm, "nfev": ex["nfev"]})
out["multistart"] = runs
out["optimiser_spread"] = {k: float(max(abs(r[k] - ref[k]) for r in runs)) for k in KEYS}
out["optimiser_spread_rel"] = {k: out["optimiser_spread"][k] / abs(ref[k]) for k in KEYS}

# 3. objective profile along each parameter (other two re-fitted would be costlier; here: 1-D cuts through the minimum)
zones, wells, gobs, gsd = M.load_inputs()
resid = M.make_resid(zones, wells, gobs, gsd, tag="v_prof")
p0 = [ref["k_sand_m_per_d"], ref["k_gravel_m_per_d"], ref["recharge_mm_per_yr"]]
prof = {}
for i, n in enumerate(M.NAMES):
    xs = np.geomspace(M.LO[i], M.HI[i], 9)
    vals = []
    for x in xs:
        p = list(p0)
        p[i] = x
        try:
            r = resid(p)
            vals.append(float(r @ r))
        except Exception as e:  # a dry model far from the minimum
            vals.append(None)
    prof[n] = {"x": xs.tolist(), "phi": vals}
out["profiles_1d"] = prof

# 4. solver closure: default-like closure (1e-6) against the reference (1e-9) at the calibrated parameters
s9 = M.forward(p0, zones, wells, tag="v_c9", new_well=True)
s6 = M.forward(p0, zones, wells, tag="v_c6", new_well=True, dvclose=1e-6)
ib = list(wells["well"]).index(M.PRED_WELL)
out["closure_1e-6_vs_1e-9"] = {"head_b08_pred_m": float(s6["h"][ib] - s9["h"][ib]), "river_gain": s6["gain"] - s9["gain"]}

# 5. grid refinement (50 m cells; the request prescribes 100 m cells, so this is information on the discretisation
#    error of the forward model, at the calibrated parameters) and a recalibration on the refined grid
s2 = M.forward(p0, zones, wells, tag="v_f2", new_well=True, refine=2)
out["refine2_fixed_parameters"] = {"head_b08_pred_m": float(s2["h"][ib] - s9["h"][ib]),
                                   "river_gain_pred_L_per_s": s2["gain"] - s9["gain"]}
# 5b. a choice the request leaves open only if it were silent: Newton formulation instead of the standard one
an, _ = M.solve(variant="newton", tag="v_newton")
out["newton_recalibrated"] = an
out["newton_shift_over_tol"] = {k: abs(an[k] - ref[k]) / (t * abs(ref[k]) if kind == "rel" else t)
                                for k, (kind, t) in M.TOL.items()}
a2, _ = M.solve(tag="v_f2cal", refine=2)
out["refine2_recalibrated"] = a2

# 6. water balance of the graded flow at the calibrated parameters: recharge - wells - canal = river gain
import flopy  # noqa: E402
ws = M.workspace("v_c9", HERE)
bud = flopy.utils.CellBudgetFile(ws / "m.cbc", precision="double")
tot = {t.decode().strip(): float(bud.get_data(text=t)[0]["q"].sum()) for t in bud.get_unique_record_names()
       if t.decode().strip() in ("RCHA", "RCH", "WEL", "CHD", "RIV")}
bud.close()
out["budget_m3_per_d_prediction"] = tot
out["budget_residual_m3_per_d"] = float(sum(tot.values()))
out["recharge_check_m3_per_d"] = p0[2] / 1000 / M.YEAR * 15e6

(HERE / "verification.json").write_text(json.dumps(out, indent=1))
clean_binaries(HERE / "ws")
print(json.dumps({k: out[k] for k in ("reference", "optimiser_spread", "optimiser_spread_rel", "closure_1e-6_vs_1e-9",
                                      "refine2_fixed_parameters", "refine2_recalibrated", "newton_recalibrated", "newton_shift_over_tol", "budget_m3_per_d_prediction",
                                      "budget_residual_m3_per_d", "recharge_check_m3_per_d")}, indent=1))
for r in runs:
    print(r)
