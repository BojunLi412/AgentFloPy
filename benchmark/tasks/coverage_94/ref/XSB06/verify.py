"""XSB06 verification. Writes verification.json.  Run on a compute node:  srun ... -c 8 python verify.py"""
import json, os, shutil
import numpy as np
from multiprocessing import Pool
from scipy.linalg import solve_banded
import model as M
HERE = os.path.dirname(os.path.abspath(__file__))
W = os.path.join(HERE, "run_verify")
CASES = [("ref", {}), ("dt_48_per_year", dict(nstp=48)), ("dt_12_per_year", dict(nstp=12)), ("closure_1e-7", dict(dvclose=1e-7)), ("ndelaycells_39", dict(ndelaycells=39)),
         ("open_newton", dict(newton=True)), ("run_to_2200", dict(year_end=2200)),
         ("open_update_material_properties", dict(csub_extra=dict(update_material_properties=True))),
         ("open_effective_stress_lag", dict(csub_extra=dict(effective_stress_lag=True))),
         ("alt_bed_pcs_far_below", dict(bed_pcs="own_pressure_x3"))]

def one(a):
    n, kw = a
    if kw.get("bed_pcs") == "own_pressure_x3":          # any preconsolidation offset at or below the bed's own stress must give the reference
        import types
        orig = M.build_and_run
        src = open(os.path.join(HERE, "model.py")).read().replace('pc = -ex if bed_pcs == "own_pressure" else 0.0', 'pc = -3.0 * ex - 1.0')
        ns = {"__file__": os.path.join(HERE, "model.py"), "__name__": "model_alt"}
        exec(compile(src, "model_alt", "exec"), ns)
        return n, ns["build_and_run"](os.path.join(W, n))
    return n, M.build_and_run(os.path.join(W, n), **kw)

def independent(ref):
    """All keys from the simulated heads at the site, without CSUB: stresses rebuilt with the site specific gravities,
    logarithmic compression law, finite-difference solution of one clay bed that starts at the earlier pore pressure."""
    sgm, sgs = M.GAMMA_MOIST / M.GAMMA_W, M.GAMMA_SAT / M.GAMMA_W
    t = np.array(ref["_t"]); h = {k: np.array(ref["_h"][str(k)] if str(k) in ref["_h"] else ref["_h"][k]) for k in (1, 2, 3)}
    b1, b2, b3 = M.BOTM
    gs1 = (M.TOP - h[1]) * sgm + (h[1] - b1) * sgs
    gs2 = gs1 + (b1 - b2) * sgs
    gs3 = gs2 + (b2 - b3) * sgs
    es2, es3 = gs2 - (h[2] - b2), gs3 - (h[3] - b3)
    es_mf6 = {k: np.array(ref["_es"][str(k)] if str(k) in ref["_es"] else ref["_es"][k]) for k in (2, 3)}
    stress_err = max(float(np.abs(es2 - es_mf6[2]).max()), float(np.abs(es3 - es_mf6[3]).max()))
    # layer 2: no-delay clay over the whole thickness, overconsolidated by 20 kPa
    s2 = es2 - 0.5 * (b1 - b2) * (sgs - 1.0)
    pcs = s2[0] + M.OC_MARGIN_KPA / M.GAMMA_W
    c2 = np.zeros(len(t)); tot = 0.0
    for i in range(1, len(t)):
        a, b = s2[i - 1], s2[i]
        if b > pcs:
            tot += (b1 - b2) / (1 + M.E0_L2) * (M.CR_L2 * np.log10(pcs / a) + M.CC_L2 * np.log10(b / pcs)); pcs = b
        else:
            tot += (b1 - b2) / (1 + M.E0_L2) * M.CR_L2 * np.log10(b / a)
        c2[i] = tot
    # layer 3: sand (elastic) and two clay beds (finite differences, 60 nodes per bed)
    s3 = es3 - 0.5 * (b2 - b3) * (sgs - 1.0)
    sand = ((b2 - b3) - M.N_BEDS * M.B_BED) / (1 + M.E0_SAND3) * M.CR_SAND3 * np.log10(s3 / s3[0])
    nz = 60; dz = M.B_BED / nz
    zc = 0.5 * (b2 + b3) + 0.5 * M.B_BED - (np.arange(nz) + 0.5) * dz        # bed centred on the cell centre
    A = es3 + h[3]                                                            # sigma'_node = A - h_node - (z - bot)(sgs - 1)
    off = (zc - b3) * (sgs - 1.0)
    hb = np.full(nz, ref["h_pre_site_l3"])                                    # bed starts at the pore pressure of the earlier steady state
    sig = A[0] - hb - off
    pc = sig.copy()                                                           # normally consolidated at its own pore pressure
    wc = M.porosity(M.E0_BED) * 9806.65 * 4.6512e-10
    cond = M.KV_BED / dz
    cc, cr = M.CC_BED / (1 + M.E0_BED), M.CR_BED / (1 + M.E0_BED)
    def strain(s_old, s_new, pcn):
        return np.where(s_new > pcn, cr * np.log10(pcn / s_old) + cc * np.log10(s_new / pcn), cr * np.log10(s_new / s_old))
    bed = np.zeros(len(t)); cb = 0.0
    for k in range(1, len(t)):
        dt = t[k] - t[k - 1]; dA = A[k] - A[k - 1]; hc = h[3][k]
        hn = hb.copy()
        for it in range(200):
            sn = A[k] - hn - off
            de = strain(sig, sn, pc)
            ds = sn - sig
            tang = np.where(sn > pc, cc, cr) * 0.4342944819 / sn
            S = np.where(np.abs(ds) > 1e-9, de / np.where(np.abs(ds) > 1e-9, ds, 1.0), tang)
            ab = np.zeros((3, nz)); rhs = np.zeros(nz)
            diag = -dz * (S + wc) / dt * np.ones(nz)
            diag[1:] -= cond; diag[:-1] -= cond; ab[0, 1:] = cond; ab[2, :-1] = cond
            diag[0] -= 2 * cond; diag[-1] -= 2 * cond
            rhs += -dz * S * dA / dt - dz * (S + wc) / dt * hb
            rhs[0] -= 2 * cond * hc; rhs[-1] -= 2 * cond * hc
            ab[1] = diag
            new = solve_banded((1, 1), ab, rhs)
            if np.abs(new - hn).max() < 1e-10:
                hn = new; break
            hn = new
        sn = A[k] - hn - off
        cb += dz * float(np.sum(strain(sig, sn, pc)))
        pc = np.maximum(pc, sn); sig = sn; hb = hn
        bed[k] = cb
    c3 = M.N_BEDS * bed + sand
    tot_mm = (c2 + c3) * 1000.0
    i25 = int(np.argmin(np.abs(t - 26 * M.DPY))); ioff = int(np.argmin(np.abs(t - 31 * M.DPY)))
    j = np.where(tot_mm >= M.LIMIT_UP_MM)[0][0]
    tl = t[j - 1] + (M.LIMIT_UP_MM - tot_mm[j - 1]) / (tot_mm[j] - tot_mm[j - 1]) * (t[j] - t[j - 1])
    return {"compaction_l2_2025_mm": float(c2[i25] * 1000), "compaction_l3_2025_mm": float(c3[i25] * 1000), "days_to_100mm": float(tl),
            "residual_subsidence_2080_mm": float(tot_mm[-1]), "minimum_after_shutdown_mm": float(tot_mm[ioff:].min()),
            "max_abs_difference_of_rebuilt_effective_stress_m": stress_err}

if __name__ == "__main__":
    with Pool(int(os.environ.get("XSB_POOL", "8"))) as p:
        res = dict(p.map(one, CASES, chunksize=1))
    ref = res["ref"]; a = M.to_answer(ref)
    num = [k for k in M.KEYS if a[k] is not None]
    out = {"reference": a}
    for n in ("dt_48_per_year", "dt_12_per_year", "closure_1e-7", "ndelaycells_39", "open_newton", "open_update_material_properties",
              "open_effective_stress_lag", "alt_bed_pcs_far_below"):
        b = M.to_answer(res[n])
        out[n + "_pct"] = {k: round(100.0 * (b[k] / a[k] - 1.0), 3) for k in num}
        out[n + "_pct"]["days_after_shutdown_back_to_50mm"] = b["days_after_shutdown_back_to_50mm"]
    ind = independent(ref)
    out["independent_calculation"] = {"values": ind, "difference_pct": {k: round(100.0 * (ind[k] / a[k] - 1.0), 3) for k in num}}
    L = res["run_to_2200"]
    tt, tot = np.array(L["_t"]), np.array(L["_tot"])
    yr = lambda y: float(np.interp((y - M.YEAR0 + 1) * M.DPY, tt, tot))
    out["infeasible_key_proof"] = {"limit_mm": M.LIMIT_BACK_MM, "subsidence_at_shutdown_mm": ref["subsidence_at_shutdown_mm"], "maximum_mm_and_year": [ref["max_subsidence_mm"], ref["year_of_max"]],
                                   "minimum_between_shutdown_and_end_of_2080_mm": ref["min_subsidence_after_shutdown_mm"],
                                   "subsidence_end_of_year_mm": {str(y): yr(y) for y in (2031, 2035, 2040, 2050, 2060, 2080, 2120, 2200)},
                                   "minimum_between_shutdown_and_end_of_2200_mm": L["min_subsidence_after_shutdown_mm"],
                                   "long_run": "same model and time steps as the reference (24 per year), continued to the end of 2200",
                                   "long_run_matches_reference_at_end_of_2080_mm": [yr(2080), ref["subsidence_end_mm"]],
                                   "inelastic_compaction_end_of_2080_mm_layers_2_3": ref["inelastic_l2_l3_end_mm"],
                                   "heads_site_end_of_2080_m": ref["heads_site_end"], "heads_site_2000_m": ref["h_2000_site"],
                                   "margin": "minimum after shutdown / limit = %.2f" % (ref["min_subsidence_after_shutdown_mm"] / M.LIMIT_BACK_MM)}
    out["states"] = {k: ref[k] for k in ("excess_at_site_m", "h_2000_site", "h_pre_site_l3", "delay_head_first_step", "heads_site_2025", "min_head3_site", "min_head_l3_field_end",
                                         "max_head1_field_end", "es_site_2000", "max_abs_pct_discrepancy", "outer_iterations_max_mean", "runtime_s", "compaction_l1_end_mm")}
    json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
    for k, v in out.items():
        print(k, json.dumps(v))
    shutil.rmtree(W, ignore_errors=True)
    for d in os.listdir(HERE):
        if d.startswith("run_verify"):
            shutil.rmtree(os.path.join(HERE, d), ignore_errors=True)
