"""XSB04 verification runs. Writes verification.json.  Run on a compute node:  srun ... -c 12 python verify.py"""
import json, os, shutil
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.linalg import solve_banded
import model as M
HERE = os.path.dirname(os.path.abspath(__file__))
W = os.path.join(HERE, "run_verify")
ans = json.load(open(os.path.join(HERE, "answer.json")))
QMAX = ans["max_rate_ML_per_d"]
FULL = os.environ.get("XSB04_VERIFY_PART", "all") == "all"
CASES = [("ref", {}), ("dt_24_per_year", dict(nstp=24)), ("dt_6_per_year", dict(nstp=6)), ("closure_1e-6", dict(dvclose=1e-6)), ("ndelaycells_39", dict(ndelaycells=39)),
         ("open_newton", dict(newton=True)), ("open_no_water_compressibility", dict(beta=0.0)),
         ("rate_3", dict(q_mld=3.0)), ("rate_6", dict(q_mld=6.0)), ("rate_12", dict(q_mld=12.0)), ("rate_0", dict(q_mld=0.0)),
         ("rate_max_minus_0.1", dict(q_mld=QMAX - 0.1)), ("rate_max", dict(q_mld=QMAX)), ("rate_max_plus_0.1", dict(q_mld=QMAX + 0.1))]

def one(a):
    return a[0], M.run_case(os.path.join(W, a[0]), **a[1])

def delay_bed_fd(t, haq, b, nb, nz=200):
    """one doubly draining bed of thickness b, normally consolidated at the start, head-based, driven by haq(t); returns nb x compaction (m)"""
    dz = b / nz
    h = np.full(nz, haq[0]); hpc = h.copy()
    wc = M.THETA_CLAY * M.GAMMAW * M.BETA
    cond = M.KV_BED / dz; comp = np.zeros(len(t)); c = 0.0
    for k in range(1, len(t)):
        dt = t[k] - t[k - 1]; hb = haq[k]
        inel = np.ones(nz, bool)
        for it in range(100):
            ssk = np.where(inel, M.SSKV_BED, M.SSKE_BED)
            rhs = -dz / dt * (np.where(inel, M.SSKE_BED * (h - hpc) + M.SSKV_BED * hpc, M.SSKE_BED * h) + wc * h)
            A = np.zeros((3, nz)); diag = -dz * (ssk + wc) / dt
            diag[1:] -= cond; diag[:-1] -= cond; A[0, 1:] = cond; A[2, :-1] = cond
            diag[0] -= 2 * cond; diag[-1] -= 2 * cond; rhs[0] -= 2 * cond * hb; rhs[-1] -= 2 * cond * hb
            A[1] = diag
            hn = solve_banded((1, 1), A, rhs)
            new = hn < hpc
            if (new == inel).all():
                break
            inel = new
        c += dz * np.sum(np.where(inel, M.SSKE_BED * (h - hpc) + M.SSKV_BED * (hpc - hn), M.SSKE_BED * (h - hn)))
        hpc = np.minimum(hpc, hn); h = hn; comp[k] = c
    return nb * comp

def nodelay(hs, b, sske, sskv):
    hpc = hs[0]; c = 0.0; out = [0.0]
    for i in range(1, len(hs)):
        h0, h1 = hs[i - 1], hs[i]
        if h1 < hpc:
            c += b * (sske * (h0 - hpc) + sskv * (hpc - h1)); hpc = h1
        else:
            c += b * sske * (h0 - h1)
        out.append(c)
    return np.array(out)

if __name__ == "__main__":
    with Pool(min(12, len(CASES))) as p:
        res = dict(p.map(one, CASES, chunksize=1))
    ref = res["ref"]
    key3 = lambda r: {"subsidence_design_mm": r["max_subsidence_mm"], "years_to_limit_design": r["years_to_limit"], "drawdown_town_design_m": r["drawdown_town_m"]}
    kr = key3(ref)
    out = {"reference_design_run": kr, "answer": {k: ans[k] for k in M.KEYS}}
    for n in ("dt_24_per_year", "dt_6_per_year", "closure_1e-6", "ndelaycells_39", "open_newton", "open_no_water_compressibility"):
        out[n + "_pct"] = {k: round(100.0 * (v / kr[k] - 1.0), 3) for k, v in key3(res[n]).items()}
    out["response_max_subsidence_mm_vs_rate"] = {f"{q:g}": res[n]["max_subsidence_mm"] for q, n in ((0, "rate_0"), (3, "rate_3"), (6, "rate_6"), (9, "ref"), (12, "rate_12"))}
    out["bracket_of_the_largest_rate"] = {f"{QMAX - 0.1:.3f}": res["rate_max_minus_0.1"]["max_subsidence_mm"], f"{QMAX:.3f}": res["rate_max"]["max_subsidence_mm"],
                                           f"{QMAX + 0.1:.3f}": res["rate_max_plus_0.1"]["max_subsidence_mm"], "limit_mm": M.LIMIT_MM,
                                           "largest_check_structure_at_max_rate": max(res["rate_max"]["subsidence_mm"], key=res["rate_max"]["subsidence_mm"].get)}
    # independent calculation at the three check structures from the simulated heads of layers 2 and 3
    t = np.array(ref["_t"])
    beds = pd.read_csv(os.path.join(M.INPUTS, "clay_beds.csv"))
    ind, series = {}, []
    for nm, d in ref["_cs"].items():
        r0, c0 = d["cell"]
        b = beds[(beds["row"] == r0 + 1) & (beds["col"] == c0 + 1)].iloc[0]
        nb, tot = float(b["n_beds"]), float(b["total_clay_m"])
        h2, h3 = np.array(d["h2"]), np.array(d["h3"])
        c3 = delay_bed_fd(t, h3, tot / nb, nb) + (d["l3_thick"] - tot) * M.SSKE_SAND3 * (h3[0] - h3)
        c2 = nodelay(h2, d["l2_thick"], M.SSKE_L2, M.SSKV_L2)
        tot_mm = (c2 + c3) * 1000.0
        series.append(tot_mm)
        ind[nm] = {"cell_row_col": [r0 + 1, c0 + 1], "n_beds": nb, "total_clay_m": tot, "layer2_mm": [float(c2[-1] * 1000), d["l2_mm"]],
                   "layer3_mm": [float(c3[-1] * 1000), d["l3_mm"]], "subsidence_30yr_mm": [float(tot_mm[-1]), d["sub_mm"][-1]]}
    mx = np.max(series, axis=0)
    j = np.where(mx >= M.LIMIT_MM)[0][0]
    tl = (t[j - 1] + (M.LIMIT_MM - mx[j - 1]) / (mx[j] - mx[j - 1]) * (t[j] - t[j - 1])) / M.DPY
    ind["largest_of_three_30yr_mm"] = [float(mx[-1]), ref["max_subsidence_mm"]]
    ind["years_to_limit_first_structure"] = [float(tl), ref["years_to_limit"]]
    ind["first_structure_at_limit"] = list(ref["_cs"])[int(np.argmax([s_[j] for s_ in series]))]
    ind["format"] = "[independent, MF6 CSUB]"
    out["independent_calculation_at_check_structures"] = ind
    cb = ref["_cum_csub"]
    vol = sum(cb[f"CSUB-{n}_IN"] - cb[f"CSUB-{n}_OUT"] for n in ("CGELASTIC", "ELASTIC", "INELASTIC"))
    out["volume_balance_m3"] = {"zdisplacement_x_area": ref["_zdisp_volume_m3"], "csub_skeletal_budget": vol, "diff_pct": round(100 * (vol / ref["_zdisp_volume_m3"] - 1), 5)}
    out["states_design_run"] = {k: ref[k] for k in ("max_abs_pct_discrepancy", "min_sat_thickness_l1", "min_head3_minus_top3", "max_head1_minus_top", "outer_iterations_max_mean", "cells")}
    out["states_rate_12"] = {k: res["rate_12"][k] for k in ("min_sat_thickness_l1", "min_head3_minus_top3")}
    out["no_new_wells"] = {"max_subsidence_mm": res["rate_0"]["max_subsidence_mm"], "drawdown_town_m": res["rate_0"]["drawdown_town_m"]}
    json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))
    shutil.rmtree(W, ignore_errors=True)
