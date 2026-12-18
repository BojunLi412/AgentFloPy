"""HTR05 verification: (1) closed loop - the synthetic data came from Kd = 0.35 L/kg, half-life 2.2 yr on the
same grid with a 2-day step, so the fit must recover them; (2) refit from a different starting point; (3) refit
with a 5-day step; (4) prediction with the true parameters."""
import json
from pathlib import Path
import numpy as np
import model as m
from trcommon import first_crossing, YEAR

HERE = Path(__file__).resolve().parent
ref = json.loads((HERE / "answer.json").read_text())
out = {"reference": ref, "true_kd": m.KD_TRUE, "true_half_life_yr": m.THALF_TRUE_YR}
t, _, csw = m.sim_run(HERE / "verify_truth_pred", m.KD_TRUE, m.THALF_TRUE_YR)
out["prediction_with_true_parameters_yr"] = first_crossing(t, csw, m.THR) / YEAR
for name, kw in {"start2": dict(x0=(np.log(0.6), np.log(3.5))), "dt5": dict(dt=5.0)}.items():
    a = m.run(HERE / f"verify_{name}", **kw)
    out[name] = {k: {"value": a[k], "rel_change": (a[k] - ref[k]) / ref[k]} for k in ref}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
