"""Independent verification of the XPS01 reference answer.
1. grid refinement: 25-m cells (release points unchanged) -> every key change < tol/2
2. time-step refinement: 4 time steps per monthly stress period -> change < tol/2
3. alternative formulation: PRT coupled through a GWF-PRT exchange in the same simulation instead of FMI
4. balances: GWF budget percent discrepancy (all periods) and particle accounting (every released particle
   terminates, none time out)
Writes verification.json."""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as M           # noqa: E402
import _trapkit as K        # noqa: E402


def budget_discrepancy(lst):
    vals = []
    with open(lst) as f:
        for line in f:
            m = re.search(r"PERCENT DISCREPANCY\s*=\s*([-\d.Ee+]+)", line)
            if m:
                vals.append(abs(float(m.group(1))))
    return max(vals) if vals else None


def main():
    tol = K.load_tol()
    ref = K.load_ref()
    out = {"reference": ref, "checks": {}}
    for name, opts in [("grid_refinement_25m", dict(refine=2)), ("time_step_refinement_4", dict(nstp=4)),
                       ("exchange_instead_of_fmi", dict(coupling="exchange"))]:
        a = M.run_case(os.path.join(HERE, "work", "verify_" + name), **opts)
        diag = a.pop("_diag")
        s = K.shift(ref, a, tol)
        ok = all((v["shift_over_tol"] is not None and v["shift_over_tol"] < 0.5) for v in s.values())
        out["checks"][name] = {"answer": a, "shift_over_tol": {k: v["shift_over_tol"] for k, v in s.items()},
                               "all_below_half_tol": ok, "diag": diag}
        print(name, ok, {k: v["shift_over_tol"] for k, v in s.items()})
    a = M.run_case(os.path.join(HERE, "work", "verify_base"))
    diag = a.pop("_diag")
    disc = budget_discrepancy(os.path.join(HERE, "work", "verify_base", "gwf", "gwf.lst"))
    out["checks"]["balances"] = {"max_abs_gwf_budget_percent_discrepancy": disc,
                                 "particles_released": diag["n_released"],
                                 "termination_status_counts": diag["status_counts"],
                                 "no_timeouts": 10 not in diag["status_counts"],
                                 "all_terminated": sum(diag["status_counts"].values()) == diag["n_released"]}
    print(out["checks"]["balances"])
    with open(os.path.join(HERE, "verification.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
