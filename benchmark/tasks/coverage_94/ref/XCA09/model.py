"""XCA09 reference: calibrate riverbed leakance and specific storage of the delivered Brandt levee model to the
piezometer response to the June 2023 flood; predict the design flood (peak head at PZ-3, largest cumulative net
river inflow, peak ditch discharge).

The delivered model is loaded from inputs/XCA09/model and edited.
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

INP = HERE.parents[1] / "inputs" / "XCA09"
GAUGE_ZERO = 26.35                           # m a.s.l., zero of the river gauge (request)
THICK = 15.0                                 # m, thickness of the gravel (top 28 m, bottom 13 m in the model)
SD = {"PZ1": 0.01, "PZ2": 0.01, "PZ3": 0.03}
LPS = 86.4
NAMES = ["leakance", "specific_storage"]
LO, HI, START = [0.005, 1e-6], [2.0, 1e-3], [0.05, 1e-5]
TOL = {"phi_min": ("rel", 0.04), "riverbed_leakance_per_d": ("rel", 0.03), "specific_storage_per_m": ("rel", 0.04),
       "peak_head_pz3_design_m": ("abs", 0.01), "max_river_inflow_volume_design_m3": ("rel", 0.02),
       "peak_ditch_flow_design_L_per_s": ("rel", 0.03)}


def load_csv(name):
    return np.genfromtxt(INP / name, delimiter=",", names=True)


def write_ts(ws, rows, method="LINEAR"):
    lines = ["BEGIN attributes", "  NAMES stage", f"  METHODS {method}", "END attributes", "", "BEGIN timeseries"]
    lines += [f"  {t:.8f}  {v:.4f}" for t, v in rows] + ["END timeseries", ""]
    (ws / "lv.riv.ts").write_text("\n".join(lines))


def forward(p, tag="run", event="2023", variant=None, refine_t=1):
    """Run the delivered model with a new stage record. Returns heads at the piezometers at the reading times (2023)
    or the design-flood summary values."""
    leak, ss = p
    rec = load_csv("river_stage_2023.csv" if event == "2023" else "design_flood.csv")
    days = rec["time_h"][-1] / 24.0
    stage = GAUGE_ZERO + rec["stage_cm"] / 100.0                 # cm above gauge zero -> m a.s.l.
    off = 0.0 if variant == "no_time_offset" else 1.0            # the flood starts after the 1-day steady period
    tday = rec["time_h"] if variant == "ts_hours_as_days" else rec["time_h"] / 24.0   # trap: hours used as days
    rows = [(off + t, v) for t, v in zip(tday, stage)]
    if off > 0:
        rows = [(0.0, stage[0])] + rows                          # pre-flood stage during the steady period
    else:
        rows = rows + [(days + 1.0, stage[-1])]
    ws = workspace(tag, HERE)
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(str(ws))
    gwf = sim.get_model("lv")
    sim.tdis.perioddata = [(1.0, 1, 1.0), (float(days), int(round(days * 12)) * refine_t, 1.0)]   # 2-hour steps
    # storage: the delivered STO has the option STORAGECOEFFICIENT, so its SS array holds S = Ss x thickness
    gwf.sto.ss = ss if variant == "ss_into_s_array" else ss * THICK
    # riverbed leakance is the auxiliary column 'leak' (AUXMULTNAME); the conductance column holds the bed area
    spd = gwf.riv.stress_period_data.get_data()[0]
    if variant == "cond_column_replaced":
        spd["cond"] = leak * spd["cond"]                         # trap: conductance written, multiplier left at 0.05
    else:
        spd["leak"] = leak
    gwf.riv.stress_period_data = {0: spd}
    sim.write_simulation(silent=True)
    # the stage varies linearly between readings (METHOD LINEAR, as in the delivered file); trap: readings held
    write_ts(ws, rows, "STEPWISE" if variant == "ts_stepwise" else "LINEAR")
    if variant != "obs_digits4":                                 # the delivered OBS file rounds to 4 significant digits
        txt = (ws / "lv.obs").read_text().splitlines()
        (ws / "lv.obs").write_text("\n".join(l for l in txt if "DIGITS" not in l.upper()) + "\n")
    run_mf6(ws)
    o = read_obs(ws / "lv.obs.csv")
    q = read_obs(ws / "lv.riv.obs.csv")
    d = read_obs(ws / "lv.drn.obs.csv")
    t = o["TIME"]
    out = {"time": t}
    dt = np.diff(np.concatenate([[0.0], t]))
    if event == "2023":
        pz = load_csv("piezometers_2023.csv")
        tm = 1.0 + pz["time_h"] / 24.0
        idx = [int(np.argmin(np.abs(t - x))) for x in tm]
        if variant != "no_time_offset":
            assert np.allclose(t[idx], tm, atol=1e-6)
        if variant == "no_time_offset":
            idx = [int(np.argmin(np.abs(t - x))) for x in pz["time_h"] / 24.0]
        for n in SD:
            out[n] = o[n][idx]
            out[n + "_0"] = o[n][0]
    # cumulative net volume from the river into the aquifer since the start of the flood (m3): sum of rate x step
    flood = t > 1.0 + 1e-9
    cum = np.cumsum((q["RIVER"] * dt)[flood])
    out["cum_riv_max"] = float(cum.max())
    out["cum_riv_in_only"] = float(np.cumsum((np.maximum(q["RIVER"], 0.0) * dt)[flood]).max())
    out["ditch_max_Lps"] = float((-d["DITCH"]).max() / (1.0 if variant == "ditch_no_conversion" else LPS))
    out["pz3_peak"] = float(o["PZ3"].max())
    out["pz3_peak_time_d"] = float(t[int(np.argmax(o["PZ3"]))] - 1.0)
    out["min_head"] = float(min(o[n].min() for n in SD))
    return out


def make_resid(variant=None, tag="cal", **kw):
    pz = load_csv("piezometers_2023.csv")

    def resid(p):
        s = forward(p, tag=tag, variant=variant, **kw)
        return np.concatenate([(pz[f"{n}_m"] - s[n]) / (1.0 if variant == "unweighted" else SD[n]) for n in SD])

    return resid, 3 * len(pz)


def solve(variant=None, start=None, method="lsq", tag=None, verbose=False, **kw):
    tag = tag or (variant or "ref")
    resid, nobs = make_resid(variant=variant, tag=tag, **kw)
    fit = Fitter(resid, NAMES, LO, HI)
    res = fit.lsq(start or START) if method == "lsq" else fit.nelder_mead(start or START)
    p = [res["p"][n] for n in NAMES]
    des = forward(p, tag=tag, event="design", variant=variant, **kw)
    vol = des["cum_riv_in_only"] if variant == "inflow_only_volume" else des["cum_riv_max"]
    ans = {"phi_min": res["phi"], "riverbed_leakance_per_d": p[0], "specific_storage_per_m": p[1],
           "peak_head_pz3_design_m": des["pz3_peak"], "max_river_inflow_volume_design_m3": vol,
           "peak_ditch_flow_design_L_per_s": des["ditch_max_Lps"]}
    extra = {"nfev": fit.nfev, "nobs": nobs, "pz3_peak_time_design_d": des["pz3_peak_time_d"], "min_head_design": des["min_head"]}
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
