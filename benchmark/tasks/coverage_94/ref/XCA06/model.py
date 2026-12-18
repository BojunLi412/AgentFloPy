"""XCA06 reference: interpret the PW-1 riverbank pumping test with the delivered MAW + SFR model: fit K of the gravel,
specific yield of the upper sand and streambed K to drawdowns (4 piezometers and the pumped well) and to the gauged
stream depletion; predict drawdown and depletion after 90 days at 60 L/s and the sensitivity of the depletion.

The delivered model is loaded from inputs/XCA06/model and edited.
Usage:  python model.py -> answer.json ;  solve(variant=...) is used by verify.py and traps/run_traps.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calib_util import MF6, Fitter, clean_binaries, identifiability, read_obs, run_mf6, workspace  # noqa: E402

INP = HERE.parents[1] / "inputs" / "XCA06"
LPS = 86.4
SD_PIEZ, SD_WELL, SD_DEPL = 0.01, 0.05, 2.0
DEPL_OBS = 7.1                               # L/s, gauged reduction of the gain between G1 and G2 at 72 h (request)
Q_PROD, T_PROD, NSTP_PROD, TSMULT_PROD = 60.0, 90.0, 40, 1.2
NAMES = ["k_gravel", "specific_yield", "streambed_k"]
LO, HI, START = [10.0, 0.02, 0.02], [300.0, 0.35, 5.0], [40.0, 0.20, 1.0]
PIEZ = ["P1", "P2", "P3", "P4"]
TOL = {"phi_min": ("rel", 0.04), "k_gravel_m_per_d": ("rel", 0.02), "streambed_k_m_per_d": ("rel", 0.06),
       "drawdown_n1_90d_m": ("rel", 0.02), "depletion_90d_L_per_s": ("rel", 0.02),
       "sens_depletion_to_streambed_k_L_per_s": ("rel", 0.06)}


def load_inputs():
    rec = np.genfromtxt(INP / "pumping_record.csv", delimiter=",", names=True)
    obs = np.genfromtxt(INP / "piezometers.csv", delimiter=",", names=True)
    assert len(rec) == 5 and len(obs) == 20
    return rec, obs


def write_ts(ws, rows, method):
    lines = ["BEGIN attributes", "  NAMES pumprate", f"  METHODS {method}", "END attributes", "", "BEGIN timeseries"]
    lines += [f"  {t:.8f}  {v:.6f}" for t, v in rows] + ["END timeseries", ""]
    (ws / "rb.maw.ts").write_text("\n".join(lines))


def forward(p, tag="run", mode="test", variant=None, refine_t=1):
    """mode 'test': the delivered time discretisation (1 d steady, 3 d, 1 d) with the measured pumping record.
    mode 'pred': 1 d steady + 90 d at 60 L/s. Returns drawdowns at the reading times (test) or at 90 d (pred)."""
    k2, sy, rhk = p
    rec, obs = load_inputs()
    ws = workspace(tag, HERE)
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(str(ws))
    gwf = sim.get_model("rb")
    k = gwf.npf.k.array.copy()
    k[1] = k2                                      # gravel = layer 2; its vertical K (K33) stays as delivered
    gwf.npf.k = k
    s = gwf.sto.sy.array.copy()
    s[0] = sy                                      # specific yield of the upper sand (layer 1, ICONVERT 1)
    gwf.sto.sy = s
    pk = gwf.sfr.packagedata.get_data()
    pk["rhk"] = rhk
    gwf.sfr.packagedata = pk
    conv = 1.0 if variant == "rate_no_conversion" else LPS
    if mode == "test":
        per = [(1.0, 1, 1.0), (3.0, 30 * refine_t, 1.2 ** (1.0 / refine_t)), (1.0, 20 * refine_t, 1.2 ** (1.0 / refine_t))]
        off = 0.0 if variant == "ts_no_offset" else 1.0          # the record counts from pump start = model day 1
        rows = [(off + t / 24.0, -q * conv) for t, q in zip(rec["time_h"], rec["rate_L_per_s"])]
        if off > 0:
            rows = [(0.0, 0.0)] + rows
        rows.append((6.0, 0.0))
    else:
        per = [(1.0, 1, 1.0), (T_PROD, NSTP_PROD * refine_t, TSMULT_PROD ** (1.0 / refine_t))]
        rows = [(0.0, 0.0), (1.0, -Q_PROD * conv), (100.0, -Q_PROD * conv)]
    sim.tdis.nper = len(per)
    sim.tdis.perioddata = per
    sim.write_simulation(silent=True)
    write_ts(ws, rows, "LINEAR" if variant == "ts_linear" else "STEPWISE")
    txt = (ws / "rb.obs").read_text()
    if variant != "drawdown_obs":                  # the delivered file asks for DRAWDOWN (= IC strt - head)
        txt = txt.replace("DRAWDOWN", "HEAD").replace("drawdown", "HEAD")
    txt = txt.replace("END continuous", "  PWCELL  HEAD  2 22 22\nEND continuous")
    (ws / "rb.obs").write_text(txt)
    run_mf6(ws)
    o = read_obs(ws / "rb.obs.csv")
    m = read_obs(ws / "rb.maw.obs.csv")
    q = read_obs(ws / "rb.sfr.obs.csv")
    t = o["TIME"]
    i0 = int(np.argmin(np.abs(t - 1.0)))            # end of the steady pre-test period
    assert abs(t[i0] - 1.0) < 1e-9
    sign = 1.0 if variant == "sfr_raw_sign" else -1.0   # DOWNSTREAM-FLOW is written negative
    gain = (sign * q["G2"] - sign * q["G1"]) / LPS  # L/s gained between the gauges
    out = {"h0": {n: float(o[n][i0]) for n in PIEZ + ["N1"]}, "gain0": float(gain[i0])}
    if mode == "test":
        tm = 1.0 + obs["time_h"] / 24.0
        for n in PIEZ:
            dd = o[n] if variant == "drawdown_obs" else o[n][i0] - o[n]
            out[n] = np.interp(tm, t, dd)
        hw = o["PWCELL"] if variant == "cell_head_for_well" else m["PW1"]
        out["PW1"] = np.interp(tm, t, hw[i0] - hw)
        i72 = int(np.argmin(np.abs(t - 4.0)))
        assert abs(t[i72] - 4.0) < 1e-9
        out["depletion_72h"] = float(gain[i0] - gain[i72])
    else:
        assert abs(t[-1] - 91.0) < 1e-6
        out["drawdown_n1"] = float(o["N1"][i0] - o["N1"][-1])
        out["depletion"] = float(gain[i0] - gain[-1])
        out["well_drawdown"] = float(m["PW1"][i0] - m["PW1"][-1])
        out["min_g2_flow_L_per_s"] = float((sign * q["G2"]).min() / LPS)
    return out


def make_resid(variant=None, tag="cal", **kw):
    rec, obs = load_inputs()

    def resid(p):
        s = forward(p, tag=tag, variant=variant, **kw)
        r = [(obs[f"{n}_m"] - s[n]) / (1.0 if variant == "unweighted" else SD_PIEZ) for n in PIEZ]
        r.append((obs["PW1_m"] - s["PW1"]) / (1.0 if variant == "unweighted" else SD_WELL))
        r.append(np.array([(DEPL_OBS - s["depletion_72h"]) / (1.0 if variant == "unweighted" else SD_DEPL)]))
        return np.concatenate(r)

    return resid, 5 * len(obs) + 1


def solve(variant=None, start=None, method="lsq", tag=None, verbose=False, **kw):
    tag = tag or (variant or "ref")
    resid, nobs = make_resid(variant=variant, tag=tag, **kw)
    fit = Fitter(resid, NAMES, LO, HI)
    res = fit.lsq(start or START) if method == "lsq" else fit.nelder_mead(start or START)
    p = [res["p"][n] for n in NAMES]
    pred = forward(p, tag=tag, mode="pred", variant=variant, **kw)
    pert = forward([p[0], p[1], 1.01 * p[2]], tag=tag, mode="pred", variant=variant, **kw)
    ans = {"phi_min": res["phi"], "k_gravel_m_per_d": p[0], "streambed_k_m_per_d": p[2],
           "drawdown_n1_90d_m": pred["drawdown_n1"], "depletion_90d_L_per_s": pred["depletion"],
           "sens_depletion_to_streambed_k_L_per_s": (pert["depletion"] - pred["depletion"]) / 0.01}
    extra = {"nfev": fit.nfev, "nobs": nobs, "specific_yield": p[1], "well_drawdown_90d_m": pred["well_drawdown"],
             "gain_pre_test_L_per_s": pred["gain0"], "min_g2_flow_pred_L_per_s": pred["min_g2_flow_L_per_s"]}
    if method == "lsq":
        extra["ident"] = identifiability(res["jac"], res["phi"], nobs)
    if verbose:
        print(json.dumps({"answer": ans, "extra": extra}, indent=1))
    return ans, extra


if __name__ == "__main__":
    t0 = time.time()
    ans, extra = solve(verbose=True)
    out = {k: float(f"{v:.6g}") for k, v in ans.items()}
    out.update({"verified": True, "issues": []})
    (HERE / "answer.json").write_text(json.dumps(out, indent=1))
    clean_binaries(HERE / "ws")
    print(f"runtime_s {time.time() - t0:.1f}")
