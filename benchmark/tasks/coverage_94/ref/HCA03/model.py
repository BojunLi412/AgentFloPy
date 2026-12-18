"""HCA03 reference: 48-hour constant-rate aquifer test in a leaky confined aquifer (US units). Fit K and storativity of
the pumped aquifer and the vertical K of the aquitard; predict drawdown after 180 days at the design rate.

The request does not give the test pumping rate (needs_clarification); the reference uses the value of the
clarification answer: 350 gpm.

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

INP = HERE.parents[1] / "inputs" / "HCA03"

# ---- what the request states (lengths in ft, time in days inside the model) -----------------------------------------
Q_TEST_GPM = 350.0                           # from the clarification answer (not in the request)
Q_DESIGN_GPM = 250.0
GPM = 1440.0 / 7.48052                       # 1 gpm = 192.5 ft3/d
STATIC = 605.0                               # static water level in both aquifers, ft
TOP1, B1, B2, B3 = 605.0, 560.0, 540.0, 480.0   # top of layer 1 = static water table; bottoms of sand, clay, aquifer
K1, SY1 = 40.0, 0.20                         # surficial sand
SS_FIXED = 1.0e-6                            # specific storage of surficial sand and clay, 1/ft
THICK3 = B2 - B3                             # 60 ft
WELLS = {"OW-1": (52.0, 0.0), "OW-2": (0.0, 148.0), "OW-3": (-390.0, -310.0), "HOLLIS": (-1200.0, 900.0)}  # east, north of TW-1
NAMES = ["k_aquifer", "storativity", "kv_clay"]
LO, HI, START = [10.0, 1e-5, 1e-4], [500.0, 1e-2, 1.0], [50.0, 1e-3, 0.01]
T_PRED, NSTP_PRED, TSMULT_PRED = 180.0, 40, 1.3
TOL = {"phi_min_ft2": ("rel", 0.04), "k_aquifer_ft_per_d": ("rel", 0.03), "storativity": ("rel", 0.05),
       "kv_clay_ft_per_d": ("rel", 0.05), "drawdown_hollis_180d_ft": ("rel", 0.03),
       "watertable_decline_tw1_180d_ft": ("rel", 0.04)}


def load_inputs():
    w = np.loadtxt(INP / "grid_spacing.csv", skiprows=1)
    assert len(w) == 61 and abs(w[30] - 2.0) < 1e-9
    obs = np.genfromtxt(INP / "drawdown.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    return w, obs


def cell_of(w, east, north):
    """0-based (row, col) of the cell containing a point given as offsets (ft) east and north of TW-1 (centre cell)."""
    edges = np.concatenate([[0.0], np.cumsum(w)])
    centre = edges[30] + w[30] / 2.0
    x = centre + east
    y = centre - north                      # distance from the north edge of the grid
    return int(np.searchsorted(edges, y) - 1), int(np.searchsorted(edges, x) - 1)


def forward(p, w, times_min=None, tag="run", mode="test", variant=None, q_gpm=None, refine_t=1):
    """mode 'test': one time step per reading interval (times_min = reading times, minutes since pump start).
    mode 'pred': 180 days, 40 steps, multiplier 1.3. Returns drawdown (ft) at the ends of the time steps."""
    k3, stor, kvc = p
    n = len(w)
    ws = workspace(tag, HERE)
    sim = flopy.mf6.MFSimulation(sim_name="hca03", sim_ws=str(ws), exe_name=MF6)
    if mode == "test":
        t = np.asarray(times_min, float) / 1440.0
        dts = np.diff(np.concatenate([[0.0], t]))
        if variant == "coarse_steps":           # trap: 48 uniform 1-hour steps, readings taken at the nearest step end
            dts = np.full(48, 1.0 / 24.0)
        perioddata = [(float(dt), refine_t, 1.0) for dt in dts]
        q = (q_gpm or Q_TEST_GPM) * GPM
    else:
        perioddata = [(T_PRED, NSTP_PRED * refine_t, TSMULT_PRED ** (1.0 / refine_t))]
        q = (q_gpm or Q_DESIGN_GPM) * GPM
    if variant == "gal_per_day":                # trap: gpm x 1440 (gal/d) used as ft3/d
        q = q / GPM * 1440.0
    flopy.mf6.ModflowTdis(sim, nper=len(perioddata), perioddata=perioddata, time_units="DAYS")
    # closure: heads to 1e-7 ft, residual 1e-4 ft3/d (flows are about 1e5 ft3/d; tighter values hit round-off)
    if variant == "default_ims":            # open choice: flopy / MF6 default solver settings
        flopy.mf6.ModflowIms(sim)
    else:
        flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-7, inner_dvclose=1e-8,
                             rcloserecord=[1e-4, "STRICT"], outer_maximum=200, inner_maximum=500,
                             linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=n, ncol=n, delr=w, delc=w, top=TOP1, botm=[B1, B2, B3],
                            length_units="FEET")
    flopy.mf6.ModflowGwfic(gwf, strt=STATIC)
    # constant saturated thickness in every layer (ICELLTYPE 0); all units isotropic (K33 = K)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0] if variant == "layer1_unconfined_T" else 0, k=[K1, kvc, k3])
    ss3 = stor if variant == "s_as_ss" else stor / THICK3                       # trap: storativity entered as SS
    # layer 1 releases water at the water table: ICONVERT 1 so that SY is used as soon as the head is below its top
    iconv = [0, 0, 0] if variant == "iconvert_default" else [1, 0, 0]           # trap: SY silently unused
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconv, ss=[SS_FIXED, SS_FIXED, ss3], sy=[SY1, SY1, SY1],
                            transient={0: True})
    c = (2, 30, 30)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [(c, -q)]})
    cont = [("TW1L1", "HEAD", (0, 30, 30)), ("TW1L3", "HEAD", c)]
    for name, (e, nn) in WELLS.items():
        r, cc = cell_of(w, e, nn)
        cont.append((name.replace("-", ""), "HEAD", (2, r, cc)))
    flopy.mf6.ModflowUtlobs(gwf, continuous={"h_obs.csv": cont}, digits=14)
    sim.write_simulation(silent=True)
    run_mf6(ws)
    o = read_obs(ws / "h_obs.csv")
    out = {"time_min": o["TIME"] * 1440.0}
    for k in o:
        if k != "TIME":
            out[k] = STATIC - o[k]
    return out


def make_resid(w, obs, variant=None, tag="cal", **kw):
    times = np.unique(obs["time_min"]).astype(float)
    wells = ["OW-1", "OW-2", "OW-3"]

    def resid(p):
        s = forward(p, w, times, tag=tag, variant=variant, **kw)
        r = []
        for name in wells:
            m = obs["well"] == name
            idx = [int(np.argmin(np.abs(s["time_min"] - t))) for t in obs["time_min"][m]]
            if variant != "coarse_steps":
                assert np.allclose(s["time_min"][idx], obs["time_min"][m], atol=1e-6)
            d = obs["drawdown_ft"][m] - s[name.replace("-", "")][idx]
            # objective: sum over wells of the mean squared residual of that well
            r.append(d if variant == "pooled_sse" else d / np.sqrt(m.sum()))
        return np.concatenate(r)

    return resid, len(obs)


def solve(variant=None, start=None, method="lsq", tag=None, verbose=False, q_test=None, **kw):
    w, obs = load_inputs()
    tag = tag or (variant or "ref")
    resid, nobs = make_resid(w, obs, variant=variant, tag=tag, q_gpm=q_test, **kw)
    fit = Fitter(resid, NAMES, LO, HI)
    res = fit.lsq(start or START) if method == "lsq" else fit.nelder_mead(start or START)
    p = [res["p"][nm] for nm in NAMES]
    pred = forward(p, w, tag=tag, mode="pred", variant=variant, **kw)
    ans = {"phi_min_ft2": res["phi"], "k_aquifer_ft_per_d": p[0], "storativity": p[1], "kv_clay_ft_per_d": p[2],
           "drawdown_hollis_180d_ft": float(pred["HOLLIS"][-1]), "watertable_decline_tw1_180d_ft": float(pred["TW1L1"][-1])}
    extra = {"nfev": fit.nfev, "nobs": nobs, "drawdown_tw1_cell_180d_ft": float(pred["TW1L3"][-1]),
             "end_time_pred_d": float(pred["time_min"][-1] / 1440.0)}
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
