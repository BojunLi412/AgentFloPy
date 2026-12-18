"""HSB03 verification. Writes verification.json (numbers quoted in the key file)."""
import json, os, shutil
import numpy as np, pandas as pd
from scipy.linalg import solve_banded
import model as M
HERE = os.path.dirname(os.path.abspath(__file__))
W = os.path.join(HERE, "run_verify")
ref = M.build_and_run(os.path.join(W, "ref"))
def diff(r):
    d = {k: round(float(100.0 * (r[k] / ref[k] - 1.0)), 3) for k in M.KEYS[:3]}
    d["days_to_150mm_abs_days"] = round(float(r["days_to_150mm"] - ref["days_to_150mm"]), 2)
    return d
out = {"reference": {k: float(ref[k]) for k in M.KEYS}, "format_of_differences": "percent for the three compaction keys, days for days_to_150mm"}
# 1. refinement
out["time_steps_halved_120_per_interval"] = diff(M.build_and_run(os.path.join(W, "a"), steps=120))
out["time_steps_540_per_interval"] = diff(M.build_and_run(os.path.join(W, "a"), steps=540))
out["aquitard_30_layers"] = diff(M.build_and_run(os.path.join(W, "a"), n_aqt=30))
out["aquitard_60_layers"] = diff(M.build_and_run(os.path.join(W, "a"), n_aqt=60))
# 2. permitted choices
out["open_monthly_steps_6_per_interval"] = diff(M.build_and_run(os.path.join(W, "a"), steps=6))
out["open_12_steps_per_interval"] = diff(M.build_and_run(os.path.join(W, "a"), steps=12))
out["open_linearend_time_series_60_steps"] = diff(M.build_and_run(os.path.join(W, "a"), ts_method="linearend"))
out["open_linearend_time_series_12_steps"] = diff(M.build_and_run(os.path.join(W, "a"), ts_method="linearend", steps=12))
out["open_no_water_compressibility"] = diff(M.build_and_run(os.path.join(W, "a"), beta=0.0))
out["open_ghb_conductance_100"] = diff(M.build_and_run(os.path.join(W, "a"), ghb_cond=100.0))
out["open_ghb_conductance_1e6"] = diff(M.build_and_run(os.path.join(W, "a"), ghb_cond=1.0e6))
out["open_transient_start_from_equilibrium_profile_no_steady_period"] = diff(M.build_and_run(os.path.join(W, "a"), steady_start=False))
# 3. spread over the plausible range of the missing value (inelastic specific storage of the clay)
out["missing_value_spread"] = {f"sskv_{s:g}": {k: float(r[k]) if r[k] == r[k] else None for k in M.KEYS}
                               for s in (1e-4, 2e-4, 1e-3, M.SSKE_CLAY) for r in [M.build_and_run(os.path.join(W, "a"), sskv=s)]}

# 4. independent calculation of all four keys (no MF6): implicit finite differences for the aquitard with elastic/inelastic
#    switching, exact bookkeeping for the no-delay interbeds and the sands, heads linear between measurements, 1-day steps.
rec = pd.read_csv(os.path.join(M.INPUTS, "water_levels.csv"))
days, up, lo = rec["days"].values.astype(float), rec["head_upper_m"].values, rec["head_lower_m"].values
kv = M.KV_CLAY_MS * 86400.0
wc = M.GAMMAW * M.BETA
def independent(nz, dt=1.0):
    dz = 30.0 / nz
    zc = (np.arange(nz) + 0.5) * dz
    h = up[0] + (lo[0] - up[0]) * zc / 30.0; hpc = h.copy()
    hib = lo[0]; hpc_ib = lo[0]
    t = np.arange(0.0, days[-1] + 1e-9, dt)
    hu, hl = np.interp(t, days, up), np.interp(t, days, lo)
    aq, ib, snd = np.zeros(len(t)), np.zeros(len(t)), np.zeros(len(t))
    cond = kv / dz; ca = 0.0; ci = 0.0
    for k in range(1, len(t)):
        inel = np.zeros(nz, bool)
        for it in range(50):
            ssk = np.where(inel, M.SSKV_CLAY, M.SSKE_CLAY)
            A = np.zeros((3, nz)); rhs = np.zeros(nz)
            rhs += -dz / dt * (np.where(inel, M.SSKE_CLAY * (h - hpc) + M.SSKV_CLAY * hpc, M.SSKE_CLAY * h) + M.THETA_CLAY * wc * h)
            diag = -dz * (ssk + M.THETA_CLAY * wc) / dt
            diag[1:] -= cond; diag[:-1] -= cond
            A[0, 1:] = cond; A[2, :-1] = cond
            diag[0] -= 2 * cond; diag[-1] -= 2 * cond
            rhs[0] -= 2 * cond * hu[k]; rhs[-1] -= 2 * cond * hl[k]
            A[1] = diag
            hn = solve_banded((1, 1), A, rhs)
            new = hn < hpc
            if (new == inel).all():
                break
            inel = new
        ca += dz * np.sum(np.where(inel, M.SSKE_CLAY * (h - hpc) + M.SSKV_CLAY * (hpc - hn), M.SSKE_CLAY * (h - hn)))
        hpc = np.minimum(hpc, hn); h = hn
        # no-delay interbeds of the lower aquifer follow the aquifer head directly
        if hl[k] < hpc_ib:
            ci += M.B_INTERBEDS_LOWER * (M.SSKE_CLAY * (hib - hpc_ib) + M.SSKV_CLAY * (hpc_ib - hl[k])); hpc_ib = hl[k]
        else:
            ci += M.B_INTERBEDS_LOWER * M.SSKE_CLAY * (hib - hl[k])
        hib = hl[k]
        aq[k], ib[k] = ca, ci
        snd[k] = 25.0 * M.SSKE_SAND * (up[0] - hu[k]) + (50.0 - M.B_INTERBEDS_LOWER) * M.SSKE_SAND * (lo[0] - hl[k])
    tot = (aq + ib + snd) * 1000.0
    i_low = int(np.argmin(np.abs(t - 6759.0)))
    j = np.where(tot >= M.LIMIT_MM)[0][0]
    tl = t[j - 1] + (M.LIMIT_MM - tot[j - 1]) / (tot[j] - tot[j - 1]) * (t[j] - t[j - 1])
    return {"compaction_total_mm": float(tot[-1]), "compaction_aquitard_mm": float(aq[-1] * 1000.0),
            "compaction_after_2008_low_mm": float(tot[-1] - tot[i_low]), "days_to_150mm": float(tl)}
for nz in (15, 150):
    r = independent(nz)
    out[f"independent_python_solution_{nz}_nodes"] = {"values": r, "difference_from_reference": diff(r)}
out["states"] = {"min_head_lower_aquifer_m (top of lower aquifer -65)": ref["_min_head_lower_m"], "head_lag_at_last_measurement_m": ref["_head_err_upper_lower_at_end_m"],
                 "upper_sand_mm": ref["_upper_sand_mm"], "lower_aquifer_mm": ref["_lower_aquifer_mm"]}
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
shutil.rmtree(W, ignore_errors=True)
