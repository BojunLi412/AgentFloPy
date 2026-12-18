"""ETR04 verification: superposed third-type analytical pulse; time-step and grid refinement."""
import json
from pathlib import Path
import numpy as np
import model as m
from ana import third_type

HERE = Path(__file__).resolve().parent
v = m.K * m.GRAD / m.POR
D = m.ALPHA * v
x = m.XWELL + 0.25
t = np.arange(1.0, m.TEND + 0.001, 0.01)
c = m.C0 * (third_type(x, t, v, D) - np.where(t > m.TPULSE, third_type(x, np.maximum(t - m.TPULSE, 1e-9), v, D), 0))
i = np.argmax(c)
td = np.arange(1, 251)
cd = np.interp(td, t, c)
j = np.argmax(cd)
ref = json.loads((HERE / "answer.json").read_text())
fine, _, _ = m.run(HERE / "verify_fine", dx=0.25, steps_per_day=20)
coarse, _, _ = m.run(HERE / "verify_coarse", dx=1.0, steps_per_day=4)
out = {"reference": ref, "analytical_peak_mg_per_L": float(c[i]), "analytical_peak_time_d": float(t[i]),
       "analytical_daily_peak": float(cd[j]), "analytical_daily_peak_day": int(td[j]),
       "fine_dx0.25_dt0.05": fine, "coarse_dx1_dt0.25": coarse, "rel_err_peak_vs_analytical": (ref["peak_conc_mg_per_L"] - c[i]) / c[i]}
(HERE / "verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
