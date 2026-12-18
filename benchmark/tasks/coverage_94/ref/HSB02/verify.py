"""HSB02 verification runs. Writes verification.json (numbers quoted in the key file).
Heavy (several 1-5 minute runs): run on a compute node:  srun ... -c 8 python verify.py"""
import json, os, shutil, sys
import numpy as np
from multiprocessing import Pool
import model as M
HERE = os.path.dirname(os.path.abspath(__file__))
W = os.path.join(HERE, "run_verify")

CASES = [("ref", {}), ("dt_half", dict(nstp_per_year=96)), ("dt_monthly", dict(nstp_per_year=12)), ("grid_330ft", dict(refine=2)),
         ("open_variablecv", dict(variablecv=True)), ("open_newton", dict(newton=True)), ("open_ndelaycells_39", dict(ndelaycells=39)),
         ("open_default_closure_200_outer", dict(ims=dict(outer_maximum=200))),
         ("alt_effective_stress_formulation", dict(csub_extra=dict(initial_preconsolidation_head=True))),
         # equivalent input routes for the stated preconsolidation head of 365 ft (must give the reference)
         ("same_absolute_pcs_specified_initial_preconsolidation_stress", dict(pcs0=M.PRECON_HEAD, csub_extra=dict(head_based=True, specified_initial_preconsolidation_stress=True))),
         ("same_absolute_pcs_specified_initial_interbed_state_h0_380", dict(pcs0=M.PRECON_HEAD, h0_delay=M.H0, csub_extra=dict(head_based=True, specified_initial_interbed_state=True)))]

def one(a):
    n, kw = a
    r = M.build_and_run(os.path.join(W, n), **kw)
    return n, r

def delay_bed_fd(t, haq, b, nb, nz=200):
    """Independent finite-difference solution of one doubly draining clay bed (thickness b) driven by the aquifer head
    series haq(t): head-based, elastic above the preconsolidation head, inelastic below, water compressibility included.
    Returns the compaction series of nb such beds."""
    dz = b / nz
    h = np.full(nz, M.H0); hpc = np.full(nz, M.PRECON_HEAD)
    wc = M.THETA_CLAY * M.GAMMAW_FT * M.BETA_FT
    comp = np.zeros(len(t)); c = 0.0
    cond = M.KV_CLAY / dz
    for k in range(1, len(t)):
        dt = t[k] - t[k - 1]; hb = haq[k]
        inel = h < hpc                                   # regime guess: stays as in the previous step
        for it in range(100):
            A = np.zeros((3, nz)); rhs = np.zeros(nz)
            ssk = np.where(inel, M.SSKV_CLAY, M.SSKE_CLAY)
            stor = dz * (ssk + wc) / dt
            # storage: elastic from h_old to hpc, inelastic below hpc
            rhs += -dz / dt * (np.where(inel, M.SSKE_CLAY * (h - hpc) + M.SSKV_CLAY * hpc, M.SSKE_CLAY * h) + wc * h)
            diag = -stor.copy()
            diag[1:] -= cond; diag[:-1] -= cond
            A[0, 1:] = cond; A[2, :-1] = cond
            diag[0] -= 2 * cond; diag[-1] -= 2 * cond
            rhs[0] -= 2 * cond * hb; rhs[-1] -= 2 * cond * hb
            A[1] = diag
            from scipy.linalg import solve_banded
            hn = solve_banded((1, 1), A, rhs)
            new = hn < hpc
            if (new == inel).all():
                break
            inel = new
        c += dz * np.sum(np.where(inel, M.SSKE_CLAY * (h - hpc) + M.SSKV_CLAY * (hpc - hn), M.SSKE_CLAY * (h - hn)))
        hpc = np.minimum(hpc, hn); h = hn
        comp[k] = c
    return nb * comp

if __name__ == "__main__":
    with Pool(min(12, len(CASES))) as p:
        res = dict(p.map(one, CASES, chunksize=1))
    ref = res["ref"]
    out = {"reference": {k: float(ref[k]) for k in M.KEYS}}
    for n, r in res.items():
        if n == "ref":
            continue
        out[n + "_pct"] = {k: round(float(100.0 * (r[k] / ref[k] - 1.0)), 3) for k in M.KEYS}
        out[n + "_pct"]["max_abs_budget_discrepancy_pct"] = r["_max_abs_pct_discrepancy"]
    # independent finite-difference delay-bed calculation at the monitoring point, driven by the simulated aquifer heads
    t, h3 = np.array(ref["_t"]), np.array(ref["_h3"])
    beq, neq = M.equivalent(M.LENS_A)
    fd = delay_bed_fd(t, h3, beq, neq) + (M.BOTM[1] - M.BOTM[2] - sum(M.LENS_A)) * M.SSKE_SAND * (M.H0 - h3)
    i3 = int(np.argmin(np.abs(t - 3 * M.DPY)))
    j = np.where(fd >= M.LIMIT_FT)[0][0]
    tl = t[j - 1] + (M.LIMIT_FT - fd[j - 1]) / (fd[j] - fd[j - 1]) * (t[j] - t[j - 1])
    out["independent_delay_bed_finite_difference_200_nodes"] = {
        "time_to_limit_days": [float(tl), round(100 * (tl / ref["time_to_limit_days"] - 1), 3)],
        "subsidence_3yr_ft": [float(fd[i3]), round(100 * (fd[i3] / ref["subsidence_3yr_ft"] - 1), 3)],
        "subsidence_25yr_ft": [float(fd[-1]), round(100 * (fd[-1] / ref["subsidence_25yr_ft"] - 1), 3)], "format": "[value, % difference from CSUB]"}
    s = M.H0 - h3[-1]
    out["ultimate_compaction_for_final_drawdown_ft"] = float(sum(M.LENS_A) * (M.SSKE_CLAY * 15.0 + M.SSKV_CLAY * (s - 15.0)) + (600.0 - 90.0) * M.SSKE_SAND * s)
    cb = ref["_cum_csub"]
    vol = sum(cb[f"CSUB-{n}_IN"] - cb[f"CSUB-{n}_OUT"] for n in ("CGELASTIC", "ELASTIC", "INELASTIC"))
    out["volume_balance_ft3"] = {"zdisplacement_x_area": ref["_zdisp_volume_ft3"], "csub_skeletal_budget": vol, "diff_pct": round(100 * (vol / ref["_zdisp_volume_ft3"] - 1), 5)}
    out["reference_run"] = {"max_abs_budget_discrepancy_pct": ref["_max_abs_pct_discrepancy"], "min_head_by_layer_ft": ref["_min_head_by_layer"],
                            "outer_iterations_max_mean": ref["_outer_iterations_max_mean"], "runtime_s": ref["_runtime_s"]}
    json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))
    shutil.rmtree(W, ignore_errors=True)
