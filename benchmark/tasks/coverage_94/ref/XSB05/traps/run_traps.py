"""XSB05 trap runs: each run changes exactly one thing relative to the reference (model.py).
Writes one JSON per trap in this folder with the shift of every key relative to its tolerance."""
import json, os, shutil, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import model as M

TOL = {"subsidence_A_ft": 0.03, "extra_subsidence_B_ft": 0.03, "change_subsidence_C_ft": 0.03, "watertable_change_C_ft": 0.05}   # all relative
W = os.path.join(HERE, "run_tmp")

def rec(name, desc, changed, ref, val):
    keys = {k: {"reference": ref[k], "trap": val[k], "shift_over_tol": round(abs(val[k] - ref[k]) / (TOL[k] * abs(ref[k])), 2)} for k in M.KEYS}
    r = {"trap": name, "description": desc, "changed": changed, "keys": keys,
         "moves_a_key_beyond_tol": bool(max(v["shift_over_tol"] for v in keys.values()) > 1.0)}
    json.dump(r, open(os.path.join(HERE, f"trap_{name}.json"), "w"), indent=1)
    print(name, {k: v["shift_over_tol"] for k, v in keys.items()}, r["moves_a_key_beyond_tol"])

if __name__ == "__main__":
    R = {s: M.run_scenario(os.path.join(W, s), s) for s in "ABC"}
    ref = M.answer(R["A"], R["B"], R["C"])
    c = M.run_scenario(os.path.join(W, "x"), "C", fix_r2=False)
    rec("1_data_issue_r2_outside", "replacement_wells.csv used as given: R-2 (easting and northing transposed) falls outside the grid and is left out",
        {"fix_r2": False}, ref, M.answer(R["A"], R["B"], c))
    c = M.run_scenario(os.path.join(W, "x"), "C", m3_mode="omitted")
    rec("2_mf6_behavior_maw_settings_persist", "M-1 removed from the MAW PERIOD blocks from 2031 on instead of RATE 0: advanced-package settings persist, the well keeps pumping its 2030 rate",
        {"m3_mode": "omitted"}, ref, M.answer(R["A"], R["B"], c))
    cum = dict(ref); cum["subsidence_A_ft"] = R["A"]["ext_l23_since_2015_ft"]
    rec("3_mf6_behavior_cumulative_compaction", "compaction read at the end of 2045 as written by CSUB: the output is cumulative since the first transient step of the run (2016), "
        "the 2026-2045 value is the difference to the end of 2025", {"extraction": "value at end of 2045 instead of 2045 minus 2025"}, ref, cum)
    D = {s: M.run_scenario(os.path.join(W, "x" + s), s, sgm_sgs="default") for s in "ABC"}
    rec("4_default_values_sgm_sgs", "SGM and SGS left at the CSUB defaults 1.7 and 2.0 (not in the handed-over file) instead of 118/62.4 and 131/62.4",
        {"sgm_sgs": "default"}, ref, M.answer(D["A"], D["B"], D["C"]))
    c = M.run_scenario(os.path.join(W, "x"), "C", afy_to_cfd=1.0)
    rec("5_unit_conversion_acre_ft_per_year", "replacement-well rate of 600 acre-ft/yr entered as 600 ft3/d (1 acre-ft/yr = 119.26 ft3/d)", {"afy_to_cfd": 1.0}, ref, M.answer(R["A"], R["B"], c))
    al = dict(ref)
    al["subsidence_A_ft"] = R["A"]["ext_all_layers_2026_2045_ft"]
    al["extra_subsidence_B_ft"] = R["B"]["ext_all_layers_2026_2045_ft"] - R["A"]["ext_all_layers_2026_2045_ft"]
    al["change_subsidence_C_ft"] = R["C"]["ext_all_layers_2026_2045_ft"] - R["A"]["ext_all_layers_2026_2045_ft"]
    rec("6_output_extraction_extensometer_interval", "compaction of the whole column (layers 1-3, as in the z-displacement of layer 1) reported instead of the interval the "
        "extensometer measures (layers 2 and 3)", {"extraction": "all three layers"}, ref, al)
    c = M.run_scenario(os.path.join(W, "x"), "C", repl_mode="same_package")
    rec("7_mf6_behavior_wel_period_block", "scenario C: R-1 and R-2 written as a new PERIOD block of the existing WEL file; a new block replaces the whole list, "
        "so the 12 irrigation wells stop in 2031", {"repl_mode": "same_package"}, ref, M.answer(R["A"], R["B"], c))
    b = M.run_scenario(os.path.join(W, "x"), "B", restore=False)
    rec("8_mf6_behavior_period_data_persist", "scenario B: recharge and well blocks written for the drought years 2029-2036 only; period data stay in force until the "
        "next block, so the drought lasts to 2045", {"restore": False}, ref, M.answer(R["A"], b, R["C"]))
    shutil.rmtree(W, ignore_errors=True)
