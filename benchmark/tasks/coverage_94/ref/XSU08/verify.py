"""XSU08 verification (grid of the delivered models; refinement in time only). Results go to verify.json.
1. Time steps halved (20 steps per 150-day phase, 4 per rest phase), all 24 sets.
2. Alternative formulation of the recovered heat: from the MWE energy rate of the warm well (MF6 budget, reference 0 C)
   minus flow x rho c x ambient temperature, instead of flow x rho c x (well temperature - ambient).
3. Advection scheme of the GWE-GWE exchange left at upstream while both models use TVD (not stated in the request).
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as m  # noqa: E402
from common import over_tol, save  # noqa: E402

if __name__ == "__main__":
    what = sys.argv[1:] or ["alt", "dt", "exchange"]
    if "alt" in what:
        res = m.run_ensemble()
        d = [abs(r["e_rec_budget"] - r["e_rec"]) / r["e_rec"] for r in res]
        save("recovered_heat_from_mwe_energy_rate", {"largest_relative_difference": float(max(d)),
                                                     "set1_MWh": [res[0]["e_rec"], res[0]["e_rec_budget"]],
                                                     "injected_heat_MWh_all_sets": [min(r["e_inj"] for r in res), max(r["e_inj"] for r in res)],
                                                     "analytic_injected_heat_MWh": 20.0 * 24 * 150 * 4.18e6 * 13.0 / 3.6e9,
                                                     "largest_rate_in_rest_phase_m3d": float(max(r["q_rest"] for r in res))})
        print("alt formulation: largest relative difference", max(d), res[0]["e_inj"], flush=True)
    if "dt" in what:
        a = m.statistics(m.run_ensemble(step_mult=2))
        save("time_step_halved", {"answer": a, "change_over_tol": over_tol(a)})
        print("dt/2", over_tol(a), flush=True)
    if "exchange" in what:
        a = m.statistics(m.run_ensemble(adv="TVD", adv_exchange="UPSTREAM"))
        save("exchange_advection_upstream_models_tvd", {"answer": a, "change_over_tol": over_tol(a)})
        print("exchange upstream", over_tol(a), flush=True)
