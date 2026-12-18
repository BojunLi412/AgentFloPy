"""HSS08: informative runs added to verify.json under 'stated_values' (how much the keys depend on numbers the text
states, and on the start state). Run after verify.py:  sr <this folder> verify_extra.py"""
import sys, json
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M
from tol import KEYS, TOL
from common import shifts, clean_binaries, DRAFT

R = json.loads((HERE / "verify.json").read_text())
ref = R["reference"]
out = {}
for name, var in [("steady_start_with_january_values", {"ss_january": True}), ("weir_conductance_x10", {"weir_cond": 5.0e5}),
                  ("weir_conductance_x0.1", {"weir_cond": 5.0e3}), ("open_ditch_K_x10", {"k_ditch": 1.0}),
                  ("seepage_conductance_x10", {"seep_leak": 10.0}), ("seepage_conductance_x0.2", {"seep_leak": 0.2}),
                  ("specific_storage_0", {"ss": 0.0}), ("no_tvk_ditch_stays_open_water", {"no_tvk": True}),
                  ("ims_complexity_simple_defaults_no_newton", {"ims_default": "simple", "newton": False}),
                  ("ims_complexity_moderate_defaults_newton", {"ims_default": "moderate"})]:
    try:
        a = M.solve(dict(var, name="x_" + name))
    except RuntimeError as e:
        out[name] = {"error": str(e)[-200:]}; print(name, "MF6 did not finish", flush=True)
        continue
    s = shifts(ref, a, TOL)
    out[name] = {"values": {k: a[k] for k in KEYS}, "shift_over_tol": {k: round(s[k]["ratio"], 3) for k in KEYS},
                 "max": round(max(x["ratio"] for x in s.values()), 3)}
    print(f"{name:36s} max shift/tol {out[name]['max']:6.2f}", flush=True)
R["stated_values"] = out
(HERE / "verify.json").write_text(json.dumps(R, indent=1, default=float))
clean_binaries(DRAFT / "scratch" / "HSS08")
