"""XSA03 trap runs (reference with one plausible wrong choice each)."""
import json, os, sys, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M
TOL = {"total_pumped_acft": ("rel", 0.01), "min_spring_cfs": ("rel", 0.02), "spring_jul31_cfs": ("rel", 0.025),
       "factor_week_aug04": ("abs", 0.03), "spring_dec31_cfs": ("rel", 0.03)}
ref = json.load(open(os.path.join(os.path.dirname(HERE), "answer.json")))
def shift(ans):
    out = {}
    for k, (kind, tol) in TOL.items():
        d = ans[k] - ref[k]
        sh = abs(d) / abs(ref[k]) if kind == "rel" else abs(d)
        out[k] = dict(value=ans[k], reference=ref[k], shift=sh, shift_over_tol=sh / tol)
    return out
TRAPS = {
 "1_mf6_wel_bound_ignored": (True, dict(), dict(var="BOUND"),
   "Daily rates written to the WEL 'BOUND' array; MF6 6.8.1 keeps well rates in 'Q' and silently ignores BOUND, so the wells pump the rates in the WEL file (January planned rates) all year."),
 "2_mf6_ts_overwrites_api_change": (True, dict(wel_mode="ts"), dict(mode="scale_on_mondays"),
   "Planned rates supplied as a STEPWISE WEL time series and the curtailment applied by scaling Q through the API on evaluation Mondays only. MF6 re-evaluates time-series-linked values at every time step (prepare_time_step), so the curtailment is lost from Tuesday on."),
 "3_mf6_persisting_api_change_compounds": (True, dict(wel_mode="monthly_blocks"), dict(mode="scale_on_mondays"),
   "Planned rates as one WEL period block per month and Q scaled in place on Mondays. An API change persists until MF6 reads the next PERIOD block, so the factor compounds week after week within a month and is reset at each month start."),
 "4_data_gallons_record_not_corrected": (False, dict(), dict(),
   "PW-2 July record (49,203,566, in gallons) used as acre-ft."),
 "5_sign_spring_simvals_not_negated": (True, dict(), dict(spring_sign=-1.0),
   "Spring discharge taken directly from the DRN SIMVALS (negative for outflow), so S < 1.4 cfs every week and the factor is always 0.6."),
 "6_units_spring_in_ft3_per_day": (True, dict(), dict(spring_units="ft3d"),
   "Spring discharge compared with the cfs thresholds while still in ft3/d (no /86400), so no curtailment is ever triggered."),
}
summary = {}
for name, (fix, bkw, rkw, desc) in TRAPS.items():
    d = os.path.join(HERE, name); os.makedirs(d, exist_ok=True)
    ws = os.path.join(d, "run")
    try:
        ans, _ = M.compute_answer(ws, fix=fix, build_kw=bkw, run_kw=rkw)
    except Exception as e:
        ans = None; err = str(e)[-300:]
    if ans is None:
        res = dict(trap=name, description=desc, error=err)
        print(name, "ERROR", err)
    else:
        res = dict(trap=name, description=desc, answer=ans, shifts=shift(ans),
                   moved_beyond_tol=[k for k, v in shift(ans).items() if v["shift_over_tol"] > 1.0])
        summary[name] = res["moved_beyond_tol"]
        print(name, {k: round(v["shift_over_tol"], 2) for k, v in res["shifts"].items()}, flush=True)
    json.dump(res, open(os.path.join(d, "result.json"), "w"), indent=1)
    shutil.rmtree(ws, ignore_errors=True)
json.dump(summary, open(os.path.join(HERE, "summary.json"), "w"), indent=1)
