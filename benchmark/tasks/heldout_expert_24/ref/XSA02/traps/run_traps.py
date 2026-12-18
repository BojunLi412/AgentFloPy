"""XSA02 trap runs (reference with one plausible wrong choice each)."""
import json, os, sys, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M
TOL = {"inlet_m3": ("rel", 0.20), "net_drainage_m3": ("rel", 0.075), "h_mw_max_m": ("abs", 0.03),
       "h_mw_min_m": ("abs", 0.03), "weir_level_day122_m": ("abs", 0.01)}
ref = json.load(open(os.path.join(os.path.dirname(HERE), "answer.json")))
def shift(ans):
    out = {}
    for k, (kind, tol) in TOL.items():
        d = ans[k] - ref[k]
        sh = abs(d) / abs(ref[k]) if kind == "rel" else abs(d)
        out[k] = dict(value=ans[k], reference=ref[k], shift=sh, shift_over_tol=sh / tol)
    return out
TRAPS = {
 "1_mf6_chd_head_lags_one_step": (dict(), dict(when="post_prepare_solve"), False,
   "New weir level written to the CHD HEAD array after prepare_solve (where modflowapi's timestep_start/stress_period_start callbacks run). MF6 copies CHD heads into the solution vector in chd_ad during prepare_solve, so the change only acts from the following day (one-step lag) unless X of the CHD cells is also set."),
 "2_mf6_chd_bound_ignored": (dict(), dict(var="BOUND"), False,
   "Weir level written to the CHD 'BOUND' array; MF6 6.8.1 keeps CHD heads in the 'HEAD' array and ignores BOUND, so the ditches stay at -0.90 m."),
 "3_storage_iconvert_default": (dict(iconvert=0), dict(), False,
   "STO ICONVERT left at its default 0 (flopy/MF6) while NPF ICELLTYPE=1 and SY=0.15 are given: MF6 then ignores SY and layer 1 uses only Ss*b storage."),
 "4_bc_seepage_conductance_per_m2": (dict(seep_cond_mode="per_m2"), dict(), False,
   "Seepage GHB conductance entered as 1/c (per m2) without multiplying by the 100-m2 cell area."),
 "5_default_crop_factor_ignored": (dict(crop=1.0), dict(), False,
   "Net recharge computed as P - ET_Makkink (crop factor 0.9 not applied)."),
 "6_time_weather_one_day_late": (dict(weather_shift=1), dict(), False,
   "Daily weather of date d applied over day d+1 (time-series times taken as interval ends)."),
 "7_sign_inlet_drainage_swapped": (dict(), dict(), True,
   "CHD budget sign misread (positive taken as discharge to the ditch), so inlet and drainage are swapped."),
}
summary = {}
for name, (bkw, rkw, swap, desc) in TRAPS.items():
    d = os.path.join(HERE, name); os.makedirs(d, exist_ok=True)
    ws = os.path.join(d, "run")
    ans, _ = M.compute_answer(ws, build_kw=bkw, run_kw=rkw, swap_sign=swap)
    res = dict(trap=name, description=desc, answer=ans, shifts=shift(ans),
               moved_beyond_tol=[k for k, v in shift(ans).items() if v["shift_over_tol"] > 1.0])
    summary[name] = res["moved_beyond_tol"]
    json.dump(res, open(os.path.join(d, "result.json"), "w"), indent=1)
    shutil.rmtree(ws, ignore_errors=True)
    print(name, {k: round(v["shift_over_tol"], 2) for k, v in res["shifts"].items()}, flush=True)
json.dump(summary, open(os.path.join(HERE, "summary.json"), "w"), indent=1)
