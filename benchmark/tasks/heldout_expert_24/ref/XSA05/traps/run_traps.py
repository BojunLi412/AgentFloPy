"""XSA05 trap runs (reference with one plausible wrong choice each). Writes traps/<name>/result.json."""
import json, os, sys, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M

TOL = {"peak_outflow_cfs": ("rel", 0.07), "time_of_peak_min": ("abs", 2.0), "runoff_depth_in": ("rel", 0.03),
       "infiltration_depth_in": ("rel", 0.02), "max_depth_outlet_in": ("rel", 0.12)}
ref = json.load(open(os.path.join(os.path.dirname(HERE), "answer.json")))

def shift(ans):
    out = {}
    for k, (kind, tol) in TOL.items():
        d = ans[k] - ref[k]
        s = abs(d) / abs(ref[k]) if kind == "rel" else abs(d)
        out[k] = dict(value=ans[k], reference=ref[k], shift=s, shift_over_tol=s / tol)
    return out

TRAPS = {
 "1_mf6_cdb_gravity_not_converted_ft_s": (dict(units=("ft", "seconds"), cdb_compensate=False),
   "Model in ft and seconds, correct DFW LENGTH_CONVERSION 3.28081, CDB width = 20-ft cell edge as documented. MF6 CDB hard-wires g = 9.80665 (it ignores the DFW conversions), so in feet the brink discharge is too small by sqrt(32.174/9.807)."),
 "2_mf6_lengthconv_1.486_ft_s": (dict(units=("ft", "seconds"), lconv_override=1.486),
   "Model in ft and seconds with DFW LENGTH_CONVERSION 1.486 (the US Manning constant); MF6 cube-roots LENGTH_CONVERSION, so it must be 3.28081."),
 "3_mf6_no_conversion_ft_s": (dict(units=("ft", "seconds"), lconv_override=False, cdb_compensate=False),
   "Model in ft and seconds without LENGTH_CONVERSION (assuming LENGTH_UNITS FEET makes MF6 convert Manning's n) and with the documented CDB width."),
 "4_exchange_cfact_length": (dict(cfact_mode="length"),
   "OLF-GWF CFACT entered as the cell edge length (the CHF-GWF meaning) instead of the cell area."),
 "5_data_mm_value_not_corrected": (dict(fix_storm=False),
   "The 65-min hyetograph value 6.91 (millimetres) used as inches."),
 "6_time_interval_end_as_start": (dict(storm_shift_min=5.0),
   "Hyetograph time stamps (interval END) used as interval start times, delaying the storm by 5 min."),
 "7_units_bedleak_no_crust_thickness": (dict(bedleak_factor=2.0),
   "BEDLEAK entered as Ks per unit time without dividing by the 0.5-ft surface-layer thickness."),
}
summary = {}
for name, (kw, desc) in TRAPS.items():
    d = os.path.join(HERE, name); os.makedirs(d, exist_ok=True)
    runs = os.path.join(d, "runs")
    ans = M.compute_answer(runs, **kw)["ans"]
    res = dict(trap=name, description=desc, answer=ans, shifts=shift(ans),
               moved_beyond_tol=[k for k, v in shift(ans).items() if v["shift_over_tol"] > 1.0])
    summary[name] = res["moved_beyond_tol"]
    json.dump(res, open(os.path.join(d, "result.json"), "w"), indent=1)
    shutil.rmtree(runs, ignore_errors=True)
    print(name, {k: round(v["shift_over_tol"], 2) for k, v in res["shifts"].items()}, flush=True)
json.dump(summary, open(os.path.join(HERE, "summary.json"), "w"), indent=1)
