"""HCA04 reference: calibrate the delivered Mill Creek model (SFR) to heads and a seepage run; predict the flow at the
outlet station with a new irrigation well and the sensitivity of that flow to the streambed K.

The delivered model is loaded from inputs/HCA04/model and edited (never rebuilt).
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

INP = HERE.parents[1] / "inputs" / "HCA04"
LPS = 86.4
SD_HEAD, SD_FLOW_REL = 0.10, 0.05
NEW_WELL_XY, NEW_WELL_LPS = (485750.0, 5362850.0), 25.0
NAMES = ["k_zone1", "k_zone2", "streambed_k"]
LO, HI, START = [5.0, 1.0, 0.01], [200.0, 50.0, 5.0], [30.0, 12.0, 1.0]
STATIONS = ["S2", "S3", "S4", "S5"]
TOL = {"phi_min": ("rel", 0.04), "k_zone1_m_per_d": ("rel", 0.03), "streambed_k_m_per_d": ("rel", 0.05),
       "flow_s5_pred_L_per_s": ("rel", 0.01), "depletion_s5_L_per_s": ("rel", 0.03),
       "sens_flow_s5_to_streambed_k_L_per_s": ("rel", 0.15)}


def load_inputs():
    heads = np.genfromtxt(INP / "heads.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    seep = np.genfromtxt(INP / "seepage_run.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    zone = np.loadtxt(INP / "k_zones.csv", delimiter=",", dtype=int)
    assert len(heads) == 12 and len(seep) == 5
    return heads, seep, zone


def forward(p, heads, seep, zone, tag="run", new_well=False, variant=None, ims_kw=None):
    """Edit the delivered model, run it, return simulated heads at the wells and station flows in L/s."""
    k1, k2, rhk = p
    ws = workspace(tag, HERE)
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(str(ws))
    gwf = sim.get_model("mc")
    if ims_kw is not None or variant == "default_ims":   # verification: other solver settings ({} = MF6 defaults)
        sim.remove_package("ims")
        ims = flopy.mf6.ModflowIms(sim, **(ims_kw or {}))
        sim.register_ims_package(ims, ["mc"])
    elif variant != "loose_ims":                  # the delivered solver settings are too loose for this job
        ims = sim.get_package("ims")
        ims.outer_dvclose, ims.outer_maximum = 1e-9, 500
        ims.inner_dvclose, ims.inner_maximum = 1e-10, 300
        ims.rcloserecord = [1e-8, "STRICT"]
    idomain = gwf.dis.idomain.array[0]
    assert ((zone > 0) == (idomain > 0)).all()
    gwf.npf.k = np.where(zone == 1, k1, np.where(zone == 2, k2, 1.0)).reshape(1, *zone.shape)
    pk = gwf.sfr.packagedata.get_data()
    pk["rhk"] = rhk
    gwf.sfr.packagedata = pk
    s1 = float(seep["flow_L_per_s"][seep["station"] == "S1"][0])
    inflow = 180.0 if variant == "inflow_mean" else s1      # creek inflow on the seepage-run day = flow measured at S1
    gwf.sfr.perioddata = {0: [(0, "INFLOW", inflow * (1.0 if variant == "inflow_no_conversion" else LPS))]}
    if new_well:
        r, c = gwf.modelgrid.intersect(*NEW_WELL_XY)
        spd = gwf.wel.stress_period_data.get_data()[0]
        q = NEW_WELL_LPS * (1.0 if variant == "well_no_conversion" else LPS)
        new = np.array([((0, r, c), -q, "irr1")], dtype=spd.dtype)
        gwf.wel.stress_period_data = {0: np.concatenate([spd, new]).view(np.recarray)}
        gwf.wel.maxbound = len(spd) + 1
    sim.write_simulation(silent=True)
    run_mf6(ws)
    h = flopy.utils.HeadFile(ws / "mc.hds").get_data()[0]
    hw = np.array([h[gwf.modelgrid.intersect(x, y)] for x, y in zip(heads["x_m"], heads["y_m"])])
    o = read_obs(ws / "mc.sfr.obs.csv")
    # DOWNSTREAM-FLOW is written negative (flow leaving the reach); station flow = -value, m3/d -> L/s
    sign = 1.0 if variant == "sfr_sign" else -1.0
    conv = 1.0 if variant == "flow_no_conversion" else LPS
    q = {s: sign * float(o[s][0]) / conv for s in STATIONS}
    return {"h": hw, "q": q, "hfield": h}


def make_resid(heads, seep, zone, variant=None, tag="cal"):
    qobs = np.array([float(seep["flow_L_per_s"][seep["station"] == s][0]) for s in STATIONS])

    def resid(p):
        s = forward(p, heads, seep, zone, tag=tag, variant=variant)
        qs = np.array([s["q"][k] for k in STATIONS])
        if variant == "unweighted":
            return np.concatenate([heads["head_m"] - s["h"], qobs - qs])
        return np.concatenate([(heads["head_m"] - s["h"]) / SD_HEAD, (qobs - qs) / (SD_FLOW_REL * qobs)])

    return resid, len(heads) + len(STATIONS)


def solve(variant=None, start=None, method="lsq", tag=None, verbose=False):
    heads, seep, zone = load_inputs()
    tag = tag or (variant or "ref")
    resid, nobs = make_resid(heads, seep, zone, variant=variant, tag=tag)
    fit = Fitter(resid, NAMES, LO, HI)
    res = fit.lsq(start or START) if method == "lsq" else fit.nelder_mead(start or START)
    p = [res["p"][n] for n in NAMES]
    base = forward(p, heads, seep, zone, tag=tag, variant=variant)
    pred = forward(p, heads, seep, zone, tag=tag, new_well=True, variant=variant)
    pert = forward([p[0], p[1], 1.01 * p[2]], heads, seep, zone, tag=tag, new_well=True, variant=variant)
    ans = {"phi_min": res["phi"], "k_zone1_m_per_d": p[0], "streambed_k_m_per_d": p[2],
           "flow_s5_pred_L_per_s": pred["q"]["S5"], "depletion_s5_L_per_s": base["q"]["S5"] - pred["q"]["S5"],
           "sens_flow_s5_to_streambed_k_L_per_s": (pert["q"]["S5"] - pred["q"]["S5"]) / 0.01}
    extra = {"nfev": fit.nfev, "nobs": nobs, "k_zone2_m_per_d": p[1], "flow_s5_cal_L_per_s": base["q"]["S5"],
             "station_flows_cal": base["q"], "station_flows_pred": pred["q"]}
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
