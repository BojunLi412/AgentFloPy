"""HHD01 reference, verification and trap cases (small JSON outputs only).  usage: python cases.py [case|all]"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m
CASES = {
    "reference": {},
    "verify_dt5d": dict(dt=5.0),
    "verify_trial_q60": dict(q_trial=60.0),
    "trap1_esl_missing_borehole_length": dict(esl_unit=86400.0),
    "trap2_chd_inflow_missing_from_ssm": dict(chd_ssm=False),
    "trap3_bulk_lambda_as_kts": dict(kts_from_bulk=False),
    "trap4_esl_positive_sign": dict(sign=1.0),
    "verify_sens_volumetric_heat_capacity_to_solids": dict(cvol_mode="wrong"),
    "verify_grid_d1": dict(d=1.0),
}
names = list(CASES) if len(sys.argv) < 2 or sys.argv[1] == "all" else [sys.argv[1]]
for name in names:
    kw = dict(CASES[name])
    out = m.solve(name, **kw)
    kw.pop("q_trial", None)
    fwd = m.run(os.path.join(m.WSROOT, name + "_fwd40"), q_wpm=40.0, **kw)
    out["tmin_bhe_at_40Wpm_C"] = fwd["tmin_bhe"]
    out["forward_40Wpm"] = fwd
    if name == "reference":
        json.dump({"q_max_W_per_m": round(out["q_max_W_per_m"], 3),
                   "tmin_bhe_at_40Wpm_C": round(out["tmin_bhe_at_40Wpm_C"], 3)},
                  open(os.path.join(HERE, "answer.json"), "w"), indent=2)
        path = os.path.join(HERE, "run_details.json")
    else:
        d = os.path.join(HERE, "traps" if name.startswith("trap") else "verify")
        os.makedirs(d, exist_ok=True)
        path = os.path.join(d, f"{name}.json")
    json.dump(out, open(path, "w"), indent=2, default=str)
    print(name, "q*", out["q_max_W_per_m"], "Tmin@40", out["tmin_bhe_at_40Wpm_C"])
