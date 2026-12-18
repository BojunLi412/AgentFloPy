"""Independent verification of the XPS02 reference answer (compute node).
1. grid refinement (12.5 m x 1.25 m cells; the 1990 field mapped cell-by-cell) and time-step refinement
   (2 steps per month): every key change < tol/2
2. consistency of the supplied 1990 chloride field: without pumping the toe must stay where it is (dynamic
   equilibrium of this model) over 1990-2039
3. salt mass balance of the GWT model (cumulative)
Writes verification.json."""
import json, os, re, sys
from multiprocessing import Pool
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as M
import _trapkit as K
RUNS = {"refine2": dict(refine=2), "nstp24": dict(nstp=24), "base": {}, "no_pumping": dict(no_pumping=True)}


def one(name):
    a = M.run_case(os.path.join(HERE, "work", "verify_" + name), **RUNS[name])
    return name, a


def cum(lst):
    txt = open(lst).read()
    blk = txt[txt.rfind("MASS BUDGET FOR ENTIRE MODEL"):]
    blk = blk[:blk.find("PERCENT DISCREPANCY") + 60]
    def grab(s):
        d = {}
        for line in s.splitlines():
            m = re.match(r"\s*([A-Z\-]+)\s*=\s*([-\d.Ee+]+)", line)
            if m:
                d[m.group(1)] = float(m.group(2))
        return d
    return grab(blk[blk.find("IN:"):blk.find("TOTAL IN")]), grab(blk[blk.find("OUT:"):blk.find("TOTAL OUT")]), \
        float(re.search(r"PERCENT DISCREPANCY =\s*([-\d.Ee+]+)", blk).group(1))


def main():
    tol = K.load_tol(); ref = K.load_ref()
    with Pool(4) as p:
        res = dict(p.map(one, list(RUNS)))
    out = {"reference": ref, "checks": {}}
    for name in ("refine2", "nstp24"):
        a = dict(res[name]); a.pop("_diag", None)
        s = K.shift(ref, a, tol)
        out["checks"][name] = {"answer": a, "shift_over_tol": {k: v["shift_over_tol"] for k, v in s.items()},
                               "all_below_half_tol": all((v["shift_over_tol"] or 0) < 0.5 for v in s.values())}
        print(name, out["checks"][name]["shift_over_tol"])
    nb = res["no_pumping"]
    out["checks"]["no_pumping_equilibrium"] = {"toe_1990_from_ic": nb["_diag"]["toe_1990_from_ic"],
                                               "toe_2024": nb["toe_2024_m"], "toe_2039": nb["toe_2039_m"]}
    inn, outt, disc = cum(os.path.join(HERE, "work", "verify_base", "gwt.lst"))
    out["checks"]["salt_budget"] = {"cumulative_in": inn, "cumulative_out": outt, "percent_discrepancy": disc}
    print(json.dumps(out["checks"]["no_pumping_equilibrium"]), disc)
    with open(os.path.join(HERE, "verification.json"), "w") as f:
        json.dump(out, f, indent=1, default=float)


if __name__ == "__main__":
    main()
