"""Run each MPK06 trap variant in its own folder and compare against the reference answer."""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(here))
import model
TOL = {"nitrate_gauge_mg_per_L": ("rel", 0.03), "nitrate_load_gauge_kg_per_d": ("rel", 0.03)}
TRAPS = {"sft_inflow_conc0": "SFT INFLOW concentrations (upstream 1.2 mg/L, effluent 22 mg/L) not set -> default 0",
         "rch_no_ssm": "recharge nitrate (14 mg/L) not passed to GWT via SSM",
         "no_time_conv": "SFR TIME_CONVERSION not set (Manning in seconds) in a day-based model"}
ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
res = {}
for t, desc in TRAPS.items():
    a = model.run(os.path.join(here, t), trap=t)
    row = {"description": desc, "normal_termination": "Normal termination" in open(os.path.join(here, t, "mfsim.lst")).read()}
    for k, (kind, tol) in TOL.items():
        sh = a[k] - ref[k]
        if kind == "rel":
            sh = sh / ref[k]
        row[k] = {"answer": a[k], "shift": sh, "shift_over_tol": abs(sh) / tol}
    res[t] = row
    print(t, json.dumps(row))
json.dump(res, open(os.path.join(here, "trap_results.json"), "w"), indent=1)
