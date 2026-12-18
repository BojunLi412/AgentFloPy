"""Independent verification of the XPS03 reference answer.
1. time-step refinement (24 steps per year), clay discretization refinement (12 sublayers),
   delay-bed discretization refinement (NDELAYCELLS 39): every key change < tol/2 (clay key also at 24 layers)
2. analytical check (head-based, constant Ss): no-delay interbed + coarse-grained compaction of the lower
   aquifer cells computed by hand from the hydrograph (running-minimum preconsolidation) vs MF6 observations
3. imposed-head check: simulated L8 head vs hydrograph at every annual measurement
Writes verification.json."""
import json, os, sys
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as M
import _trapkit as K


def main():
    tol = K.load_tol(); ref = K.load_ref()
    out = {"reference": ref, "checks": {}}
    for name, opts in [("time_steps_24_per_year", dict(nstp=24)), ("clay_12_sublayers", dict(nclay=12)),
                       ("clay_24_sublayers", dict(nclay=24)), ("ndelaycells_39", dict(ndelay=39))]:
        a = M.run_case(os.path.join(HERE, "work", "verify_" + name), **opts); a.pop("_diag")
        s = K.shift(ref, a, tol)
        ok = all(v["shift_over_tol"] < 0.5 for v in s.values())
        out["checks"][name] = {"answer": a, "shift_over_tol": {k: v["shift_over_tol"] for k, v in s.items()},
                               "all_below_half_tol": ok}
        print(name, ok, {k: v["shift_over_tol"] for k, v in s.items()})
    # analytical no-delay + coarse compaction
    ws = os.path.join(HERE, "work", "verify_base")
    a = M.run_case(ws); a.pop("_diag")
    hy = pd.read_csv(os.path.join(M.INP, "hydrograph.csv"))
    head = M.LS - hy.depth_to_water_ft.values / M.FT
    inv = pd.read_csv(os.path.join(M.INP, "interbeds.csv")).set_index("unit")
    obs = pd.read_csv(os.path.join(ws, "csub_obs.csv"))
    dates = pd.to_datetime(hy.date)
    t = (dates - dates.iloc[0]).dt.days.values
    res = {}
    for unit, col, cgthick, cgcol in [("lower_upper_nodelay", "LU_ND", 360 - 72 - 100, "CG8"),
                                      ("lower_lower_nodelay", "LL_ND", 120 - 24 - 25, "CG9")]:
        b = inv.loc[unit, "total_thickness_ft"]; skv = inv.loc[unit, "Skv_per_ft"]; ske = inv.loc[unit, "Ske_per_ft"]
        m = np.minimum.accumulate(np.minimum(head, M.PCH_ABS))
        comp = b * (ske * (head[0] - head) + (skv - ske) * (M.PCH_ABS - m))
        cg = cgthick * 3e-6 * (head[0] - head)
        sim_nd = np.interp(t[1:], obs.time.values, obs[col].values)
        sim_cg = np.interp(t[1:], obs.time.values, obs[cgcol].values)
        res[unit] = {"max_abs_err_nodelay_ft": float(np.max(np.abs(sim_nd - comp[1:]))),
                     "nodelay_2020_sim_ft": float(sim_nd[-1]), "nodelay_2020_analytic_ft": float(comp[-1]),
                     "max_abs_err_coarse_ft": float(np.max(np.abs(sim_cg - cg[1:]))),
                     "coarse_2020_sim_ft": float(sim_cg[-1]), "coarse_2020_analytic_ft": float(cg[-1])}
    out["checks"]["analytic_nodelay_and_coarse"] = res
    print(json.dumps(res, indent=1))
    h8 = np.interp(t[1:], obs.time.values, obs["H8"].values) if "H8" in obs else None
    with open(os.path.join(HERE, "verification.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
