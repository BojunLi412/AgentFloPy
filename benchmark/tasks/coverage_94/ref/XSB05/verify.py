"""XSB05 verification. Writes verification.json."""
import json, os, shutil
import numpy as np, pandas as pd
import model as M
HERE = os.path.dirname(os.path.abspath(__file__))
W = os.path.join(HERE, "run_verify")
R = {s: M.run_scenario(os.path.join(W, s), s) for s in "ABC"}
ref = M.answer(R["A"], R["B"], R["C"])
out = {"reference": ref}
def pct(kw):
    r = {s: M.run_scenario(os.path.join(W, "v" + s), s, **kw) for s in "ABC"}
    v = M.answer(r["A"], r["B"], r["C"])
    return {k: round(100.0 * (v[k] / ref[k] - 1.0), 3) for k in M.KEYS}
out["time_steps_24_per_year_pct"] = pct(dict(nstp=24))
out["time_steps_48_per_year_pct"] = pct(dict(nstp=48))
out["closure_1e-7_pct"] = pct(dict(dvclose=1e-7))
out["open_newton_pct"] = pct(dict(newton=True))
c = M.run_scenario(os.path.join(W, "x"), "C", m3_mode="inactive")
v = M.answer(R["A"], R["B"], c)
out["open_M1_sealed_status_inactive_pct"] = {k: round(100.0 * (v[k] / ref[k] - 1.0), 3) for k in M.KEYS}

# independent calculation of the compaction of layers 2 and 3 at the extensometer (effective-stress formulation):
#  (a) geostatic and effective stress rebuilt from the simulated heads with the site specific gravities,
#  (b) compaction from the logarithmic stress-strain law integrated exactly between time steps
#      (MF6 evaluates the storage coefficient at the end of each step, so the two differ by the time-discretisation error).
sgm, sgs = M.GAMMA_MOIST_PCF / M.GAMMA_W_PCF, M.GAMMA_SAT_PCF / M.GAMMA_W_PCF
csub_txt = open(os.path.join(M.INPUTS, "model", "basin.csub")).read().split("BEGIN packagedata")[1].split("END packagedata")[0].strip().splitlines()
er, ec = R["A"]["extensometer_cell_row_col"]
ib = {}
for ln in csub_txt:
    p = ln.split()
    if int(p[2]) == er and int(p[3]) == ec:
        ib[int(p[1])] = dict(pcs0=float(p[5]), thick=float(p[6]), ssv=float(p[8]), sse=float(p[9]))
ind = {}
for s in "ABC":
    S = R[s]["_series"]; g = R[s]["_geom"]
    t = np.array(S["t"]); h = {k: np.array(S[f"h{k}"]) for k in (1, 2, 3)}
    top, b1, b2, b3 = g["top"], *g["botm"]
    gs1 = (top - h[1]) * sgm + (h[1] - b1) * sgs                  # layer 1 unconfined: moist above, saturated below the water table
    gs2 = gs1 + (b1 - b2) * sgs
    gs3 = gs2 + (b2 - b3) * sgs
    es = {2: gs2 - (h[2] - b2), 3: gs3 - (h[3] - b3)}             # effective stress at the cell bottom
    stress_err = max(float(np.abs(es[k] - np.array(S[f"es{k}"])).max()) for k in (2, 3))
    comp = {}
    for k, (zt, zb) in ((2, (b1, b2)), (3, (b2, b3))):
        d = 0.5 * (zt - zb) * (sgs - 1.0)                         # shift from the cell bottom to the cell centre
        en = es[k] - d
        e0 = en[0]; pcs = e0 + ib[k]["pcs0"]
        cc, cr = ib[k]["ssv"] * e0, ib[k]["sse"] * e0             # storage x initial stress (the code's internal indices / (1 + e))
        cg = 1.0e-6 * e0
        c = np.zeros(len(t)); tot = 0.0
        for i in range(1, len(t)):
            a, b = en[i - 1], en[i]
            if b > pcs:
                tot += ib[k]["thick"] * (cr * np.log(pcs / a) + cc * np.log(b / pcs)); pcs = b
            else:
                tot += ib[k]["thick"] * cr * np.log(b / a)
            tot += ((zt - zb) - ib[k]["thick"]) * cg * np.log(b / a)
            c[i] = tot
        comp[k] = c
    i25, i45 = int(np.argmin(np.abs(t - M.T_2025))), len(t) - 1
    ind[s] = {"l23_2026_2045_ft": float((comp[2][i45] + comp[3][i45]) - (comp[2][i25] + comp[3][i25])), "mf6": R[s]["ext_l23_2026_2045_ft"],
              "max_abs_difference_of_rebuilt_effective_stress_ft": stress_err}
ia = {"subsidence_A_ft": ind["A"]["l23_2026_2045_ft"], "extra_subsidence_B_ft": ind["B"]["l23_2026_2045_ft"] - ind["A"]["l23_2026_2045_ft"],
      "change_subsidence_C_ft": ind["C"]["l23_2026_2045_ft"] - ind["A"]["l23_2026_2045_ft"]}
out["independent_log_law_calculation"] = {"per_scenario": ind, "keys": ia, "difference_pct": {k: round(100 * (ia[k] / ref[k] - 1), 3) for k in ia}}
# pumping actually applied in the last time step (listing budget): C must differ from A by the M-1 rate and by 2 x 600 acre-ft/yr
ra, rc = R["A"]["pumping_rates_last_step_ft3_per_d"], R["C"]["pumping_rates_last_step_ft3_per_d"]
out["pumping_budget_check_2045_ft3_per_d"] = {"A": ra, "C": rc, "expected_replacement_total": 2 * 600.0 * M.AFY_TO_CFD,
                                               "expected_M1_rate_2045": 240000.0 * 1.02 ** 10 * 1.015 ** 20}
out["states"] = {s: {k: R[s][k] for k in ("heads_2015", "heads_2025", "heads_2045", "max_abs_pct_discrepancy", "min_sat_thickness_l1_2045", "max_head1_minus_top_2045",
                                          "min_head2_minus_top2_2045", "mw7_head_2045_ft", "ext_l1_2026_2045_ft", "ext_l2_2026_2045_ft", "ext_l3_2026_2045_ft")} for s in "ABC"}
out["cells"] = {"extensometer_row_col": R["A"]["extensometer_cell_row_col"], "mw7_row_col": R["A"]["mw7_cell_row_col"], "replacement_wells_layer_row_col": R["C"]["replacement_cells"]}
# uncorrected data: R-2 left out
c = M.run_scenario(os.path.join(W, "x"), "C", fix_r2=False)
v = M.answer(R["A"], R["B"], c)
out["uncorrected_data_R2_left_out"] = {k: [v[k], round(100.0 * (v[k] / ref[k] - 1.0), 2)] for k in M.KEYS}
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
for k, v in out.items():
    print(k, json.dumps(v))
shutil.rmtree(W, ignore_errors=True)
