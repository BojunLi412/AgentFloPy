"""Independent verification of the XPS04 reference answer (compute node).
1. grid refinement: a finer telescoping grid (0.5-m cells near the well, growth 1.1) with keys evaluated at the
   same physical points, and time-step refinement (40 steps per 10-day period): every key change < tol/2
2. alternative formulation: injection temperature supplied by SSM through a MAW auxiliary instead of MWE
3. energy and water balance: GWF and GWE budget discrepancies, and energy injected vs stored + exported
Writes verification.json."""
import json, os, re, sys
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as M
import _trapkit as K
RUNS = {"finer_grid": dict(refine=2), "nstep40": dict(nstep=40), "ssm_aux_instead_of_mwe": dict(mwe_setting="ssm_aux"),
        "base": {}}


def one(name):
    a = M.run_case(os.path.join(HERE, "work", "verify_" + name), **RUNS[name])
    a.pop("_diag", None)
    return name, a


def budget(lst, kind):
    txt = open(lst).read()
    blk = txt[txt.rfind(kind + " BUDGET FOR ENTIRE MODEL"):]
    blk = blk[:blk.find("PERCENT DISCREPANCY") + 60]
    def grab(s):
        d = {}
        for line in s.splitlines():
            m = re.match(r"\s*([A-Z\-]+)\s*=\s*([-\d.Ee+]+)", line)
            if m:
                d[m.group(1)] = float(m.group(2))
        return d
    inn = grab(blk[blk.find("IN:"):blk.find("TOTAL IN")])
    out = grab(blk[blk.find("OUT:"):blk.find("TOTAL OUT")])
    disc = float(re.search(r"PERCENT DISCREPANCY =\s*([-\d.Ee+]+)", blk).group(1))
    return inn, out, disc


def main():
    tol = K.load_tol(); ref = K.load_ref()
    with Pool(4) as p:
        res = dict(p.map(one, list(RUNS)))
    out = {"reference": ref, "checks": {}}
    for name in ("finer_grid", "nstep40", "ssm_aux_instead_of_mwe"):
        s = K.shift(ref, res[name], tol)
        out["checks"][name] = {"answer": res[name], "shift_over_tol": {k: v["shift_over_tol"] for k, v in s.items()},
                               "all_below_half_tol": all((v["shift_over_tol"] or 0) < 0.5 for v in s.values())}
        print(name, out["checks"][name]["shift_over_tol"])
    gi, go, gd = budget(os.path.join(HERE, "work", "verify_base", "gwf.lst"), "VOLUME")
    ei, eo, ed = budget(os.path.join(HERE, "work", "verify_base", "gwe.lst"), "ENERGY")
    out["checks"]["balances"] = {"gwf_percent_discrepancy": gd, "gwe_percent_discrepancy": ed,
                                 "gwe_cumulative_in_J": ei, "gwe_cumulative_out_J": eo}
    print(json.dumps(out["checks"]["balances"]))
    with open(os.path.join(HERE, "verification.json"), "w") as f:
        json.dump(out, f, indent=1, default=float)


if __name__ == "__main__":
    main()
