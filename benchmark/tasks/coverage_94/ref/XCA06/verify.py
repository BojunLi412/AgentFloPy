"""XCA06 verification: multi-start + Nelder-Mead, optimiser spread, sensitivity with halved perturbation, time-step
refinement at fixed parameters, water balance at 90 days, state checks. Writes verification.json.
python verify.py [njobs]"""
from __future__ import annotations

import json
import sys
from multiprocessing import Pool
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402
from calib_util import clean_binaries, workspace  # noqa: E402

KEYS = list(M.TOL)
STARTS = [[12.0, 0.025, 0.025], [280.0, 0.33, 4.5], [15.0, 0.30, 3.0], [250.0, 0.03, 0.03], [80.0, 0.08, 0.3],
          [25.0, 0.15, 0.1]]


def job(a):
    kind, i = a
    if kind == "ref":
        return M.solve(tag="v_ref")
    if kind == "ms":
        return M.solve(start=STARTS[i], tag=f"v_ms{i}")
    if kind == "nm":
        return M.solve(method="nm", tag="v_nm")
    if kind == "dt2":
        return M.solve(tag="v_dt2", refine_t=2)


def over_tol(d, ref):
    return {k: abs(d[k]) / (t * abs(ref[k]) if kind == "rel" else t) for k, (kind, t) in M.TOL.items() if k in d}


def main(nj):
    out = {}
    jobs = [("ref", 0)] + [("ms", i) for i in range(len(STARTS))] + [("nm", 0), ("dt2", 0)]
    with Pool(nj) as pool:
        res = pool.map(job, jobs)
    ref, extra = res[0]
    out["reference"], out["identifiability"], out["extra"] = ref, extra.pop("ident"), extra
    n = len(STARTS)
    runs = [{"start": STARTS[i], **res[1 + i][0]} for i in range(n)]
    runs.append({"start": "stated, Nelder-Mead", **res[1 + n][0], "nfev": res[1 + n][1]["nfev"]})
    out["multistart"] = runs
    out["optimiser_spread"] = {k: float(max(abs(r[k] - ref[k]) for r in runs)) for k in KEYS}
    out["optimiser_spread_over_tol"] = over_tol(out["optimiser_spread"], ref)
    a = res[-1][0]
    out["time_steps_halved_recalibrated"] = {"answer": a, "shift_over_tol": over_tol({k: a[k] - ref[k] for k in KEYS}, ref)}

    p = [ref["k_gravel_m_per_d"], extra["specific_yield"], ref["streambed_k_m_per_d"]]
    pred = M.forward(p, tag="v_pred", mode="pred")
    sens = {}
    for f in (0.02, 0.01, 0.005):
        d = M.forward([p[0], p[1], (1 + f) * p[2]], tag="v_pert", mode="pred")["depletion"]
        sens[f"+{f * 100:g}%"] = (d - pred["depletion"]) / f
    out["sensitivity_vs_perturbation"] = sens
    out["sensitivity_halved_change_over_tol"] = abs(sens["+0.5%"] - sens["+1%"]) / (
        M.TOL["sens_depletion_to_streambed_k_L_per_s"][1] * abs(sens["+1%"]))
    fine = M.forward(p, tag="v_pred2", mode="pred", refine_t=2)
    d = {"drawdown_n1_90d_m": fine["drawdown_n1"] - pred["drawdown_n1"],
         "depletion_90d_L_per_s": fine["depletion"] - pred["depletion"]}
    out["prediction_time_step_halved"] = {"change": d, "shift_over_tol": over_tol(d, ref)}

    # water balance at 90 d against the pre-test steady state (m3/d): pumping = stream depletion (all reaches)
    # + change of the boundary flows + storage release
    ws = workspace("v_pred", HERE)
    cbc = flopy.utils.CellBudgetFile(ws / "rb.cbc", precision="double")
    kk = cbc.get_kstpkper()
    first, last = kk[0], kk[-1]

    def tot(name, kskp):
        try:
            return float(cbc.get_data(text=name, kstpkper=kskp)[0]["q"].sum())
        except Exception:
            return float(np.sum(cbc.get_data(text=name, kstpkper=kskp)[0]))
    bal = {}
    for nm in ("SFR", "CHD", "RCHA", "MAW"):
        bal[nm] = {"pre": tot(nm, first), "t90": tot(nm, last)}
    sto = sum(float(np.sum(cbc.get_data(text=t, kstpkper=last)[0])) for t in ("STO-SS", "STO-SY"))
    cbc.close()
    out["balance_m3_per_d"] = bal
    out["storage_release_t90_m3_per_d"] = sto
    out["balance_check_L_per_s"] = {
        "pumping": -bal["MAW"]["t90"] / M.LPS,
        "stream_depletion_all_reaches": (bal["SFR"]["t90"] - bal["SFR"]["pre"]) / M.LPS,
        "boundary_change": (bal["CHD"]["t90"] - bal["CHD"]["pre"]) / M.LPS,
        "storage": sto / M.LPS,
        "depletion_between_gauges_graded": pred["depletion"]}
    h = flopy.utils.HeadFile(ws / "rb.hds").get_data(kstpkper=last)
    out["state_check"] = {"min_head_layer1_minus_its_bottom_m": float(h[0].min() - 90.0), "max_head_m": float(h.max()),
                          "min_flow_at_g2_L_per_s": pred["min_g2_flow_L_per_s"]}
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))
    clean_binaries(HERE / "ws")
    print(json.dumps({k: v for k, v in out.items() if k not in ("identifiability", "multistart")}, indent=1))
    for r in runs:
        print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)
