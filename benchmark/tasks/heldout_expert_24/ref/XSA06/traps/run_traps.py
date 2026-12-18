"""XSA06 trap runs (reference with one plausible wrong choice each)."""
import json, os, sys, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M
TOL = {"headgate_volume_acft": ("rel", 0.03), "seepage_volume_acft": ("rel", 0.13), "headgate_q_hour72_cfs": ("rel", 0.02),
       "gauge_depth_hour72_ft": ("rel", 0.03), "tail_depth_hour72_ft": ("rel", 0.03)}
ref = json.load(open(os.path.join(os.path.dirname(HERE), "answer.json")))
def shift(ans):
    out = {}
    for k, (kind, tol) in TOL.items():
        d = ans[k] - ref[k]
        sh = abs(d) / abs(ref[k]) if kind == "rel" else abs(d)
        out[k] = dict(value=ans[k], reference=ref[k], shift=sh, shift_over_tol=sh / tol)
    return out
TRAPS = {
 "1_mf6_flw_bound_ignored": (dict(), dict(var="BOUND"),
   "Gate flow written to the CHF FLW 'BOUND' array; the develop build keeps FLW rates in the separate 'Q' array and ignores BOUND, so the gate stays at 30 cfs."),
 "2_mf6_cdb_gravity_not_converted_ft_s": (dict(units=("ft", "seconds"), cdb_compensate=False), dict(),
   "Model in ft and seconds with the documented CDB width (23 ft). CDB hard-wires g = 9.80665 and ignores the DFW conversions, so in feet the brink discharge for a given depth is ~1.8x too small."),
 "3_mf6_lengthconv_1.486_ft_s": (dict(units=("ft", "seconds"), lconv_override=1.486), dict(),
   "Model in ft and seconds with DFW LENGTH_CONVERSION 1.486 (US Manning constant); MF6 cube-roots LENGTH_CONVERSION, so it must be 3.28081."),
 "4_exchange_cfact_area": (dict(cfact_mode="area"), dict(),
   "CHF-GWF CFACT entered as reach length x top width (area); MF6 multiplies CFACT by the wetted perimeter itself."),
 "5_sign_cdb_simvals_not_negated": (dict(), dict(tail_sign=-1.0),
   "Tail delivery read from the CDB SIMVALS without changing sign (outflow is negative), so the controller sees a negative delivery and opens the gate to its 60-cfs limit."),
 "6_bc_normal_depth_tail": (dict(tail_bc="zdg"), dict(),
   "Tail represented with a normal-depth (ZDG) boundary instead of the free overfall (critical depth, CDB)."),
 "7_geometry_rectangular_channel": (dict(section="rect_top"), dict(),
   "Cross-section package omitted: canal treated as a hydraulically wide rectangle of 23-ft width (side slopes ignored)."),
}
summary = {}
for name, (bkw, rkw, desc) in TRAPS.items():
    d = os.path.join(HERE, name); os.makedirs(d, exist_ok=True)
    ws = os.path.join(d, "run")
    ans, _ = M.compute_answer(ws, build_kw=bkw, run_kw=rkw)
    res = dict(trap=name, description=desc, answer=ans, shifts=shift(ans),
               moved_beyond_tol=[k for k, v in shift(ans).items() if v["shift_over_tol"] > 1.0])
    summary[name] = res["moved_beyond_tol"]
    json.dump(res, open(os.path.join(d, "result.json"), "w"), indent=1)
    shutil.rmtree(ws, ignore_errors=True)
    print(name, {k: round(v["shift_over_tol"], 2) for k, v in res["shifts"].items()}, flush=True)
json.dump(summary, open(os.path.join(HERE, "summary.json"), "w"), indent=1)
