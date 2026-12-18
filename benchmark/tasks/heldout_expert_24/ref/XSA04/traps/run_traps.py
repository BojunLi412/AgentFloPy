"""XSA04 trap runs: each trap = the reference with one plausible wrong choice. Writes traps/<name>/result.json."""
import json, os, sys, shutil
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M

TOL = {"depletion_day120_cfs": ("rel", 0.06), "depletion_volume_acft": ("rel", 0.08),
       "depth_gauge_ft": ("rel", 0.03), "depth_outlet_ft": ("rel", 0.03), "creek_gain_day120_cfs": ("rel", 0.13)}
ref = json.load(open(os.path.join(os.path.dirname(HERE), "answer.json")))

def shift(ans):
    out = {}
    for k, (kind, tol) in TOL.items():
        d = ans[k] - ref[k]
        s = abs(d) / abs(ref[k]) if kind == "rel" else abs(d)
        out[k] = dict(value=ans[k], reference=ref[k], shift=s, shift_over_tol=s / tol)
    return out

TRAPS = {
  "1_mf6_lengthconv_1.486": dict(kw=dict(lconv_override=1.486),
      desc="DFW LENGTH_CONVERSION set to 1.486 (the US Manning constant k), with the ZDG roughness scaled consistently with that belief. MF6 takes the cube root of LENGTH_CONVERSION internally (unit factor = LENGTH_CONVERSION**(1/3) * TIME_CONVERSION), so it must be 3.28081 for feet."),
  "2_mf6_zdg_ignores_unitconv_ft_s": dict(kw=dict(units=("ft", "seconds"), zdg_compensate=False),
      desc="Model in ft and seconds with the correct DFW LENGTH_CONVERSION 3.28081, ZDG roughness entered as n=0.035 as documented. ZDG uses a unit factor frozen at 1.0 (it ignores the DFW conversions), so its outflow is 1.486x too small."),
  "3_mf6_no_conversion_ft_s": dict(kw=dict(units=("ft", "seconds"), lconv_override=False, tconv_override=False, zdg_compensate=False),
      desc="Model in ft and seconds, LENGTH_CONVERSION/TIME_CONVERSION omitted on the assumption that LENGTH_UNITS FEET/TIME_UNITS make MF6 convert Manning's n; DFW defaults to SI (factor 1)."),
  "4_exchange_cfact_area": dict(kw=dict(cfact_area=True),
      desc="CHF-GWF CFACT entered as reach length x channel width (RIV-style area); MF6 multiplies CFACT by the wetted perimeter itself."),
  "5_units_bedleak_no_thickness": dict(kw=dict(bedleak_factor=2.0),
      desc="BEDLEAK entered as the bed K (1.5 1/d) without dividing by the 2-ft bed thickness."),
  "6_bc_no_initial_steady_state": dict(kw=dict(steady_ic=False),
      desc="No pre-pumping steady state: the 120-day transient starts from uniform heads of 4850 ft."),
  "7_output_depletion_without_baseline": dict(kw=None,
      desc="Depletion taken as the drop in creek gain from the pre-pumping steady state to day 120 in the pumped run only (no no-pumping baseline run)."),
}

summary = {}
for name, t in TRAPS.items():
    d = os.path.join(HERE, name)
    os.makedirs(d, exist_ok=True)
    runs = os.path.join(d, "runs")
    if t["kw"] is not None:
        ans, extra = M.compute_answer(runs, **t["kw"])
    else:
        # post-processing trap on the reference runs
        ans, extra = M.compute_answer(runs)
        rp = M.results(os.path.join(runs, "pump"), M.build.__defaults__ and None or None) if False else None
        import flopy
        mp = M.build(os.path.join(runs, "pump"), pump=True, write_only=True); M.run(os.path.join(runs, "pump"))
        r = M.results(os.path.join(runs, "pump"), mp)
        g0 = r["gain_cfs"][0]
        tr = r["times_d"] > 1.0 + 1e-9
        dt = np.diff(np.concatenate([[1.0], r["times_d"][tr]]))
        ans = dict(ans)
        ans["depletion_day120_cfs"] = float(g0 - r["gain_cfs"][-1])
        ans["depletion_volume_acft"] = float(np.sum((g0 - r["gain_cfs"][tr]) * dt) * 86400.0 / M.FT3_PER_ACFT)
    res = dict(trap=name, description=t["desc"], answer=ans, shifts=shift(ans),
               moved_beyond_tol=[k for k, v in shift(ans).items() if v["shift_over_tol"] > 1.0])
    summary[name] = res["moved_beyond_tol"]
    with open(os.path.join(d, "result.json"), "w") as f:
        json.dump(res, f, indent=1)
    shutil.rmtree(runs, ignore_errors=True)   # keep the folder small
    print(name, {k: round(v["shift_over_tol"], 2) for k, v in res["shifts"].items()})
json.dump(summary, open(os.path.join(HERE, "summary.json"), "w"), indent=1)
