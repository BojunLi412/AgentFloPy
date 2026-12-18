"""XSU07 verification. Usage: python verify.py [halved] [dt] [algebra] [balance]
The grid is that of the delivered model, so refinement is in time only. Results are merged into verify.json."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as m  # noqa: E402
from common import over_tol, save  # noqa: E402

if __name__ == "__main__":
    what = sys.argv[1:] or ["halved", "dt", "algebra", "balance"]
    sd, cand = m.read_tables()
    if "halved" in what:
        for name, fac in (("halved_perturbation_factor_1.01", 1.01), ("perturbation_factor_1.04", 1.04)):
            b, J = m.jacobian(fac)
            a = m.fosm(b, J, sd, cand)
            save(name, {"answer": a, "change_over_tol": over_tol(a)})
            print(name, {k: round(v, 3) for k, v in over_tol(a).items()}, flush=True)
    if "dt" in what:
        b, J = m.jacobian(nstp_mult=2)
        a = m.fosm(b, J, sd, cand)
        save("time_step_halved", {"answer": a, "change_over_tol": over_tol(a)})
        print("dt/2", {k: round(v, 3) for k, v in over_tol(a).items()}, flush=True)
    if "algebra" in what:
        # alternative formulation: full Bayesian update of the parameter covariance, C' = (C^-1 + j^T j / r)^-1
        b, J = m.jacobian()
        a = m.fosm(b, J, sd, cand)
        C = np.diag([sd[p] ** 2 for p in m.PARS])
        s = np.array([J[p]["y"] for p in m.PARS]) * 1000.0
        alt = {}
        for c in cand:
            sc = 1.0 if c["quantity"] == "head" else 1000.0
            j = np.array([J[p][c["id"]] for p in m.PARS]) * sc
            Cp = np.linalg.inv(np.linalg.inv(C) + np.outer(j, j) / c["sd"] ** 2)
            alt[f"sd_post_{c['id']}_ugL"] = float(np.sqrt(s @ Cp @ s))
        save("posterior_by_full_covariance_update", {"alternative": alt, "reference": {k: a[k] for k in alt}})
        print(alt, {k: a[k] for k in alt})
    if "balance" in what:
        import tempfile, shutil
        import flopy
        w = tempfile.mkdtemp(prefix="xsu07b_")
        m.simulate(keep=w)
        lst = flopy.utils.Mf6ListBudget(w + "/wext.lst", budgetkey="MASS BUDGET FOR ENTIRE MODEL")
        cum = lst.get_cumulative()[-1]
        bud = {n: float(cum[n]) for n in cum.dtype.names if n not in ("totim", "time_step", "stress_period")}
        save("gwt_cumulative_mass_budget_g", bud)
        print(bud)
        shutil.rmtree(w, ignore_errors=True)
