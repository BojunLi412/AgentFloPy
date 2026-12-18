"""MSB01 verification runs. Writes verification.json (numbers quoted in the key file)."""
import json, os, shutil, numpy as np
import model as M
HERE = os.path.dirname(os.path.abspath(__file__))
W = os.path.join(HERE, "run_verify")
out = {}
ref = M.build_and_run(os.path.join(W, "ref"))
pct = lambda r: {k: round(float(100.0 * (r[k] / ref[k] - 1.0)), 3) for k in M.KEYS}
out["reference"] = {k: float(ref[k]) for k in M.KEYS}
# 1. time-step and grid refinement
out["time_steps_x4_pct"] = pct(M.build_and_run(os.path.join(W, "dt4"), nstp_mult=4))
out["grid_150m_pct"] = pct(M.build_and_run(os.path.join(W, "g2"), refine=2))
out["grid_100m_pct"] = pct(M.build_and_run(os.path.join(W, "g3"), refine=3))
# 2. choices the text leaves open
out["open_no_water_compressibility_pct"] = pct(M.build_and_run(os.path.join(W, "b0"), beta=0.0))
out["open_newton_formulation_pct"] = pct(M.build_and_run(os.path.join(W, "nw"), newton=True))
out["open_equal_steps_of_30.4375_d_pct"] = pct(M.build_and_run(os.path.join(W, "us"), uniform_steps=30.4375))
# 3. hand calculation of the compaction at the hospital from the simulated heads (head-based bookkeeping):
#    inelastic below the preconsolidation head, elastic above it, tracked step by step.
def hand(h, b, sske, sskv, cg_b=0.0, cg_s=0.0):
    hpc = h[0] - M.PRECON_OFFSET
    comp = 0.0
    for i in range(1, len(h)):
        h0, h1 = h[i - 1], h[i]
        if h1 < hpc:                                   # crosses / below preconsolidation head
            comp += sske * b * max(h0 - hpc, 0.0) + sskv * b * (min(h0, hpc) - h1)
            hpc = h1
        else:
            comp += sske * b * (h0 - h1)
        comp += cg_s * cg_b * (h0 - h1)
    return comp
t = np.array(ref["_t"]); i1 = int(np.argmin(np.abs(t - (1.0 + M.T_PUMP))))
b3 = M.B_IB_CHANNEL                                    # the hospital (column 20) lies in the channel
for nm, last in (("end_pumping", i1), ("end_recovery", len(t) - 1)):
    c2 = hand(np.array(ref["_h2"])[: last + 1], M.BOTM[0] - M.BOTM[1], M.SSKE_CLAY2, M.SSKV_CLAY2)
    c3 = hand(np.array(ref["_h3"])[: last + 1], b3, M.SSKE_CLAY3, M.SSKV_CLAY3, (M.BOTM[1] - M.BOTM[2]) - b3, M.SSKE_SAND3)
    mf = ref["_c2"][last] + ref["_c3"][last]
    out[f"hand_calc_{nm}_mm"] = {"hand": 1000 * (c2 + c3), "mf6": 1000 * mf, "diff_pct": round(100 * ((c2 + c3) / mf - 1), 4)}
# 4. volume balance of the graded quantity: areal integral of land-surface displacement = cumulative net CSUB skeletal release
cb = ref["_cum_budget_last"]
vol = sum(cb[f"CSUB-{n}_IN"] - cb[f"CSUB-{n}_OUT"] for n in ("CGELASTIC", "ELASTIC", "INELASTIC"))
out["volume_balance_m3"] = {"zdisplacement_x_area": ref["_zdisp_volume_m3"], "csub_skeletal_budget": vol,
                            "diff_pct": round(100 * (vol / ref["_zdisp_volume_m3"] - 1), 5)}
out["max_abs_budget_discrepancy_pct"] = ref["_max_abs_pct_discrepancy"]
out["states"] = {"max_predevelopment_head_layer1_m (top 45)": ref["_max_predev_head_l1"], "min_head_by_layer_m": ref["_min_head_by_layer"]}
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
shutil.rmtree(W)
