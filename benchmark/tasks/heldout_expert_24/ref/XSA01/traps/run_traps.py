"""XSA01 trap runs (reference with one plausible wrong choice each)."""
import json, os, sys, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M

TOL = {"total_pumped_mgal": ("rel", 0.02), "q_day61_gpm": ("rel", 0.02), "q_day120_gpm": ("rel", 0.02),
       "max_h_pz1_days31_60_ft": ("abs", 0.10), "pond_seepage_day120_gpm": ("rel", 0.05)}
ref = json.load(open(os.path.join(os.path.dirname(HERE), "answer.json")))

def shift(ans):
    out = {}
    for k, (kind, tol) in TOL.items():
        d = ans[k] - ref[k]
        sh = abs(d) / abs(ref[k]) if kind == "rel" else abs(d)
        out[k] = dict(value=ans[k], reference=ref[k], shift=sh, shift_over_tol=sh / tol)
    return out

TRAPS = {
 "1_mf6_wel_bound_ignored": (dict(), dict(var="BOUND"),
   "Daily rates written to the WEL 'BOUND' array (classic MF6 API examples). In MF6 6.8.1 the well rate lives in the separate 'Q' array; writes to BOUND are silently ignored, so the wells keep the rate written in the WEL input file."),
 "2_mf6_tvk_k_only": (dict(tvk_k33=False), dict(),
   "Pond cells changed with TVK 'K 150' only. TVK K changes K11 only: K33 was copied from K (or read) when NPF loaded and is not updated, so the excavated clay keeps Kv = 0.005 ft/d (layer 1: 0.8 ft/d)."),
 "3_api_deep_target_one_day_early": (dict(), dict(deep_rule="one_day_early"),
   "Deeper-stage target applied from day 60 because get_current_time() (end of the step being solved) was read as the start time of the step."),
 "4_units_gain_not_converted": (dict(), dict(gain_units=M.GPM ** 2),
   "Controller computed in model units (ft3/d) with the gain left as 80 per ft (i.e. 80 ft3/d per ft instead of 80 gpm per ft)."),
 "5_mf6_period_block_overwrites_api_rate": (dict(wel_sp3_block=True), dict(when="next_day_after_solve"),
   "Rate for day d+1 written right after the solve of day d (modflowapi timestep_end style) and the wells also listed in the WEL period block of stress period 3. MF6 re-reads a PERIOD block in prepare_time_step, so on the first day of each new stress period (day 1 and day 31) the API value is overwritten by the file value."),
 "6_output_q61_reported_off_by_one": (dict(), dict(), "POST",),
}
summary = {}
for name, spec in TRAPS.items():
    bkw, rkw, desc = spec
    d = os.path.join(HERE, name); os.makedirs(d, exist_ok=True)
    ws = os.path.join(d, "run")
    ans, log = M.compute_answer(ws, build_kw=bkw, run_kw=rkw)
    if desc == "POST":
        desc = ("Rate reported for day 61 is the value the rule computed after the day-61 solve (i.e. the day-62 rate) "
                "instead of the rate pumped during day 61.")
        qd = {dd: qq for dd, qq, _ in log}
        ans = dict(ans); ans["q_day61_gpm"] = float(qd[62])
    res = dict(trap=name, description=desc, answer=ans, shifts=shift(ans),
               moved_beyond_tol=[k for k, v in shift(ans).items() if v["shift_over_tol"] > 1.0])
    summary[name] = res["moved_beyond_tol"]
    json.dump(res, open(os.path.join(d, "result.json"), "w"), indent=1)
    shutil.rmtree(ws, ignore_errors=True)
    print(name, {k: round(v["shift_over_tol"], 2) for k, v in res["shifts"].items()}, flush=True)
json.dump(summary, open(os.path.join(HERE, "summary.json"), "w"), indent=1)
