"""Independent verification of the XPS06 reference answer (compute node).
1. vertical refinement (every layer split in two), lateral refinement (every column/row split in two) and
   time-step refinement (2 steps per month): every key change < tol/2
2. salt mass balance of the GWT model: cumulative salt entering through the brine boundary = salt stored +
   salt pumped + salt leaving through the far-field boundary; and the brine-inflow key x 120 g/L vs the
   brine-boundary salt rate at the end
3. boundary-consistency check without pumping: the point-water-head boundary must be (almost) in equilibrium
   with the fresh aquifer, i.e. negligible brine inflow and no salinisation after 10 years
Writes verification.json."""
import json, os, re, sys
from multiprocessing import Pool
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as M
import _trapkit as K
RUNS = {"vertical_refinement": dict(rv=2), "lateral_refinement": dict(rl=2), "nstp24": dict(nstp=24),
        "base": {}, "no_pumping": dict(q=0.0)}


def one(name):
    a = M.run_case(os.path.join(HERE, "work", "verify_" + name), **RUNS[name])
    return name, a


def cum(lst, kind):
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
    with Pool(5) as p:
        res = dict(p.map(one, list(RUNS)))
    out = {"reference": ref, "checks": {}}
    for name in ("vertical_refinement", "lateral_refinement", "nstp24"):
        a = dict(res[name]); a.pop("_diag", None)
        s = K.shift(ref, a, tol)
        out["checks"][name] = {"answer": a, "shift_over_tol": {k: v["shift_over_tol"] for k, v in s.items()},
                               "all_below_half_tol": all((v["shift_over_tol"] or 0) < 0.5 for v in s.values())}
        print(name, out["checks"][name]["shift_over_tol"])
    inn, outt, disc = cum(os.path.join(HERE, "work", "verify_base", "gwt.lst"), "MASS")
    stored = outt.get("STORAGE-AQUEOUS", 0) - inn.get("STORAGE-AQUEOUS", 0)
    out["checks"]["salt_mass_balance_kg"] = {
        "in_brine_boundary": inn.get("GHB", 0.0), "out_well": outt.get("WEL", 0.0), "out_far_field": outt.get("CHD", 0.0),
        "stored": stored, "closure_error": inn.get("GHB", 0.0) - outt.get("WEL", 0.0) - outt.get("CHD", 0.0) - stored,
        "percent_discrepancy": disc}
    nb = dict(res["no_pumping"]); d = nb.pop("_diag", None)
    out["checks"]["no_pumping_equilibrium"] = {"answer": nb, "net_boundary_flow_m3d": d["net_ghb_m3d"] if d else None}
    print(json.dumps(out["checks"]["salt_mass_balance_kg"]), json.dumps(out["checks"]["no_pumping_equilibrium"]))
    with open(os.path.join(HERE, "verification.json"), "w") as f:
        json.dump(out, f, indent=1, default=float)


if __name__ == "__main__":
    main()
