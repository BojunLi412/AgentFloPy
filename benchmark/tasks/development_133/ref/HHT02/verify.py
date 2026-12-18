"""HHT02 verification: (1) halving the time step (control update every 0.5 d), (2) energy balance:
cumulative WEL energy in (reinjection) minus WEL energy out (production) must equal -P*t lagged by one step,
read from the GWE listing; (3) the answer's T_prod series is also re-derived from the produced energy rate."""
import json, os, re
import numpy as np
from model import *
def cached(ws, **kw):
    """re-use a finished run (tprod.csv) instead of re-running the 10-yr API loop."""
    p = os.path.join(ws, "tprod.csv")
    if not os.path.exists(p):
        return run(ws, **kw)
    d = np.loadtxt(p, delimiter=",")
    t, T = d[:, 0], d[:, 1]
    k = np.argmax(T < TTHR)
    tt = t[k - 1] + (TTHR - T[k - 1]) / (T[k] - T[k - 1]) * (t[k] - t[k - 1])
    return {"produced_temp_10yr_C": float(T[-1]), "time_below_11p5C_d": float(tt)}


out = {}
out["ref"] = cached(os.path.join(HERE, "v_ref"))
out["dt0.5"] = cached(os.path.join(HERE, "v_dt0.5"), dt=0.5)
txt = open(os.path.join(HERE, "v_ref", "gwe.lst")).read().split("ENERGY BUDGET FOR ENTIRE MODEL")[-1]
cin = float(re.search(r"WEL =\s+([0-9.E+\-]+)\s+WEL =\s+[0-9.E+\-]+\s+SSM_WINJ", txt).group(1))
outs = txt[txt.index("OUT:"):]
cout = float(re.search(r"WEL =\s+([0-9.E+\-]+)\s+WEL =\s+[0-9.E+\-]+\s+SSM_WPROD", outs).group(1))
d = np.loadtxt(os.path.join(HERE, "v_ref", "tprod.csv"), delimiter=",")
# expected: injected energy = rho c Q sum(Tprod(prev) - dT) dt ; produced = rho c Q sum(T_cells_flowweighted) dt
rc = 1000 * 4184 * Q
dT = P_W * 86400 / rc
exp_in = rc * np.sum(d[:-1, 1] - dT) * 1.0
exp_out = rc * np.sum(d[1:, 1]) * 1.0
out["energy_check"] = {"cum_injected_J_listing": cin, "cum_injected_J_expected": exp_in,
                       "cum_produced_J_listing": cout, "cum_produced_J_from_tprod": exp_out,
                       "net_removed_by_heat_pump_J": exp_out - cin, "P_times_t_J": P_W * 86400 * NYEARS * 365}
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
