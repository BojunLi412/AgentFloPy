"""Independent verification of the XPS05 reference answer (run on a compute node, ~40 min with 3 processes).
1. grid refinement (12.5-m cells, same layering/connections rule) and time-step refinement (2 steps/month):
   every key change < tol/2
2. alternative formulation for the flow keys: both blocks in ONE DISU model with explicit IHC=2 fault
   connections (disu_check.py) -> cross-fault flow and lower-sand fraction must equal the exchange solution
3. mass balance for the mass key: integral of the GWT-GWT exchange observations vs the cumulative exchange term
   of the east-model mass budget, and closure (exchange in = storage gain + well + CHD outflow)
Writes verification.json."""
import json
import os
import re
import sys
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as M            # noqa: E402
import _trapkit as K         # noqa: E402
import disu_check as D       # noqa: E402

RUNS = {"grid_refinement_12p5m": dict(refine=2), "time_steps_24_per_year": dict(nstp=24),
        "base": {}}


def one(name):
    a = M.run_case(os.path.join(HERE, "work", "verify_" + name), **RUNS[name])
    a.pop("_diag", None)
    return name, a


def cumulative_terms(lst):
    txt = open(lst).read()
    blk = txt[txt.rfind("MASS BUDGET FOR ENTIRE MODEL"):]
    blk = blk[:blk.find("PERCENT DISCREPANCY")]
    inn = blk[blk.find("IN:"):blk.find("TOTAL IN")]
    out = blk[blk.find("OUT:"):blk.find("TOTAL OUT")]

    def grab(s):
        d = {}
        for line in s.splitlines():
            m = re.match(r"\s*([A-Z\-]+)\s*=\s*([-\d.Ee+]+)", line)
            if m:
                d[m.group(1)] = float(m.group(2))
        return d
    return grab(inn), grab(out)


def main():
    tol = K.load_tol()
    ref = K.load_ref()
    out = {"reference": ref, "checks": {}}
    with Pool(3) as p:
        res = dict(p.map(one, list(RUNS)))
    for name in ("grid_refinement_12p5m", "time_steps_24_per_year"):
        s = K.shift(ref, res[name], tol)
        out["checks"][name] = {"answer": res[name],
                               "shift_over_tol": {k: v["shift_over_tol"] for k, v in s.items()},
                               "all_below_half_tol": all(v["shift_over_tol"] < 0.5 for v in s.values())}
        print(name, out["checks"][name]["shift_over_tol"])
    q, f = D.build(os.path.join(HERE, "work", "verify_disu"))
    out["checks"]["single_disu_model"] = {"crossfault_flow_m3d": q, "frac_crossfault_into_lower_sand": f,
                                          "exchange_solution": [res["base"]["crossfault_flow_m3d"],
                                                                res["base"]["frac_crossfault_into_lower_sand"]]}
    inn, outt = cumulative_terms(os.path.join(HERE, "work", "verify_base", "teast.lst"))
    net_exg = (inn["FLOW-JA-FACE"] - outt["FLOW-JA-FACE"]) * 1e-6
    closure = (outt["STORAGE-AQUEOUS"] - inn["STORAGE-AQUEOUS"] + outt["WEL"] + outt["CHD"]) * 1e-6
    out["checks"]["mass_balance_east"] = {"obs_integrated_crossed_kg": res["base"]["tce_mass_crossed_fault_kg"],
                                          "budget_net_exchange_kg": net_exg,
                                          "storage_gain_plus_well_plus_chd_kg": closure}
    print(json.dumps(out["checks"]["single_disu_model"]), json.dumps(out["checks"]["mass_balance_east"]))
    with open(os.path.join(HERE, "verification.json"), "w") as fo:
        json.dump(out, fo, indent=1, default=float)


if __name__ == "__main__":
    main()
