"""MCA01 reference: steady calibration of two K zones and recharge to heads and a river gain; prediction with a new well.

Usage:  python model.py            -> writes answer.json (reference)
        solve(variant=...)          -> used by verify.py and traps/run_traps.py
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

INP = HERE.parents[1] / "inputs" / "MCA01"

# ---- what the request states -------------------------------------------------------------------------------------
NROW, NCOL, DX = 30, 50, 100.0
TOP, BOT = 50.0, 0.0
RIV_STAGE_W, RIV_STAGE_E = 26.0, 22.0        # stage at the centres of column 1 and column 50 (row 30)
RIV_COND = 0.25 * 20.0 * 100.0 / 1.0         # bed Kv * width * reach length / bed thickness = 500 m2/d
RIV_DEPTH = 2.0                              # river bottom = stage - 2 m
CANAL_HEAD = 21.0                            # CHD, column 50, rows 1-29
PW1 = (12, 20, 12.0)                         # row, col (1-based), L/s (pumping during the survey)
PW2_XY, PW2_Q = (3250.0, 1850.0), 20.0       # planned well: x, y (m), L/s
YEAR = 365.25
LPS = 86.4                                   # 1 L/s = 86.4 m3/d
NAMES = ["k_sand", "k_gravel", "recharge"]   # m/d, m/d, mm/yr
LO, HI, START = [1.0, 5.0, 50.0], [50.0, 200.0, 500.0], [5.0, 20.0, 150.0]
PRED_WELL = "B-08"                           # monitoring well at which the predicted head is reported
TOL = {"phi_min": ("rel", 0.04), "k_sand_m_per_d": ("rel", 0.03), "k_gravel_m_per_d": ("rel", 0.03),
       "recharge_mm_per_yr": ("rel", 0.02), "head_b08_pred_m": ("abs", 0.03), "river_gain_pred_L_per_s": ("rel", 0.02)}


def cell_of(x, y):
    """0-based (row, col) of the cell that contains (x, y); x east from the west edge, y north from the south edge."""
    return NROW - 1 - int(y // DX), int(x // DX)


def load_inputs():
    zones = np.loadtxt(INP / "zones.csv", delimiter=",", dtype=int)
    assert zones.shape == (NROW, NCOL) and set(np.unique(zones)) == {1, 2}
    wells = np.genfromtxt(INP / "heads.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    assert len(wells) == 14
    g = np.genfromtxt(INP / "river_gain.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    return zones, wells, float(g["gain_L_per_s"]), float(g["sd_L_per_s"])


def forward(p, zones, wells, tag="run", new_well=False, variant=None, refine=1, dvclose=1e-9):
    """Run the steady model. Returns simulated heads at the observation wells, the river gain (L/s), the head at PW-2."""
    k1, k2, rch_mm = p
    f = refine                                    # grid refinement factor (verification only)
    nrow, ncol, dx = NROW * f, NCOL * f, DX / f
    ws = workspace(tag, HERE)
    sim = flopy.mf6.MFSimulation(sim_name="mca01", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=dvclose, inner_dvclose=dvclose,
                         rcloserecord=[1e-7, "STRICT"], outer_maximum=200, inner_maximum=300,
                         linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m", save_flows=True,
                               newtonoptions="NEWTON" if variant == "newton" else None)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfic(gwf, strt=35.0)
    z = np.kron(zones, np.ones((f, f), dtype=int))
    k = np.where(z == 1, k1, k2)
    icelltype = 0 if variant == "confined_default" else 1
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icelltype, k=k)
    rate = rch_mm / 1000.0 / YEAR
    flopy.mf6.ModflowGwfrcha(gwf, recharge=rate)
    # river: row 30, all columns; stage linear between the centres of column 1 and column 50
    xc = (np.arange(ncol) + 0.5) * dx
    stage = RIV_STAGE_W + (RIV_STAGE_E - RIV_STAGE_W) * (xc - 50.0) / (4950.0 - 50.0)
    riv = []
    for j in range(ncol):
        for i in range(nrow - f, nrow):           # the river row (f rows when refined: conductance split evenly)
            riv.append(((0, i, j), stage[j], RIV_COND / f / f, stage[j] - RIV_DEPTH))
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv, save_flows=True)
    chd = [((0, i, ncol - 1 - jj), CANAL_HEAD) for i in range(nrow - f) for jj in range(1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    qfac = 1.0 if variant == "pump_no_conversion" else LPS
    wel = []
    r1, c1 = PW1[0] - 1, PW1[1] - 1
    q1 = -PW1[2] * qfac / f / f
    wel += [((0, r1 * f + a, c1 * f + b), q1) for a in range(f) for b in range(f)]
    r2, c2 = cell_of(*PW2_XY)
    if new_well:
        q2 = -PW2_Q * qfac / f / f
        wel += [((0, r2 * f + a, c2 * f + b), q2) for a in range(f) for b in range(f)]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", budget_filerecord="m.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    run_mf6(ws)
    h = flopy.utils.HeadFile(ws / "m.hds").get_data()[0]
    assert h.min() > 0.5, f"dry or nearly dry cell, h min {h.min()}"
    bud = flopy.utils.CellBudgetFile(ws / "m.cbc", precision="double")
    qriv = bud.get_data(text="RIV")[0]["q"].sum()         # negative: water leaves the aquifer
    gain = -qriv / LPS                                    # L/s from the aquifer to the river
    bud.close()

    def cellhead(r, c):
        return float(h[r * f:(r + 1) * f, c * f:(c + 1) * f].mean())

    hw = np.array([cellhead(*cell_of(w["x_m"], w["y_m"])) for w in wells])
    riv_margin = float((h[nrow - 1, :] - (stage - RIV_DEPTH)).min())   # > 0: every river cell head is above the river bottom
    return {"h": hw, "gain": float(gain), "h_pw2": cellhead(r2, c2), "hmin": float(h.min()), "hmax": float(h.max()),
            "riv_margin": riv_margin}


def make_resid(zones, wells, gain_obs, gain_sd, variant=None, tag="cal", **kw):
    hobs, sd = wells["head_m"].astype(float), wells["sd_m"].astype(float)

    def resid(p):
        s = forward(p, zones, wells, tag=tag, variant=variant, **kw)
        if variant == "unweighted":                      # trap: plain sum of squares, flow in L/s, head in m
            return np.append(hobs - s["h"], gain_obs - s["gain"])
        if variant == "gain_no_conversion":              # trap: simulated gain left in m3/d against L/s data
            return np.append((hobs - s["h"]) / sd, (gain_obs - s["gain"] * LPS) / gain_sd)
        return np.append((hobs - s["h"]) / sd, (gain_obs - s["gain"]) / gain_sd)

    return resid


def solve(variant=None, start=None, method="lsq", tag=None, verbose=False, **kw):
    zones, wells, gain_obs, gain_sd = load_inputs()
    tag = tag or (variant or "ref")
    fit = Fitter(make_resid(zones, wells, gain_obs, gain_sd, variant=variant, tag=tag, **kw), NAMES, LO, HI)
    res = fit.lsq(start or START) if method == "lsq" else fit.nelder_mead(start or START)
    p = [res["p"][n] for n in NAMES]
    pred = forward(p, zones, wells, tag=tag, new_well=True, variant=variant, **kw)
    base = forward(p, zones, wells, tag=tag, variant=variant, **kw)
    ib = list(wells["well"]).index(PRED_WELL)
    ans = {"phi_min": res["phi"], "k_sand_m_per_d": p[0], "k_gravel_m_per_d": p[1], "recharge_mm_per_yr": p[2],
           "head_b08_pred_m": float(pred["h"][ib]), "river_gain_pred_L_per_s": pred["gain"]}
    extra = {"nfev": fit.nfev, "gain_cal_L_per_s": base["gain"], "hmin_pred": pred["hmin"], "hmax_cal": base["hmax"],
             "head_b08_cal_m": float(base["h"][ib]), "head_pw2_cell_pred_m": pred["h_pw2"]}
    if variant is None:                                  # the calibrated state is unconfined everywhere
        assert base["hmax"] < TOP and pred["hmin"] > 5.0
        assert base["riv_margin"] > 0 and pred["riv_margin"] > 0
        extra["riv_margin_pred_m"] = pred["riv_margin"]
    if method == "lsq":
        extra["ident"] = identifiability(res["jac"], res["phi"], len(wells) + 1)
    if verbose:
        print(json.dumps({"answer": ans, "extra": extra}, indent=1))
    return ans, extra


if __name__ == "__main__":
    t0 = time.time()
    ans, extra = solve(verbose=True)
    ans_out = {k: float(f"{v:.6g}") for k, v in ans.items()}
    ans_out.update({"verified": True, "issues": []})
    (HERE / "answer.json").write_text(json.dumps(ans_out, indent=1))
    clean_binaries(HERE / "ws")
    print(f"runtime_s {time.time() - t0:.1f}")
