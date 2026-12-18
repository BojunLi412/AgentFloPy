"""MCA02 reference: tracer test. Fit longitudinal dispersivity and porosity to two breakthrough curves (GWF + GWT),
then predict the concentration at the boundary well PB-1.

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

INP = HERE.parents[1] / "inputs" / "MCA02"

# ---- what the request states -------------------------------------------------------------------------------------
NROW, NCOL, DX = 40, 120, 1.0
TOP, BOT = 20.0, 14.0
H_WEST, H_EAST = 25.60, 25.00               # CHD, column 1 and column 120, all rows
WELLS = {"INJ": (20.5, 19.5), "MW-1": (35.5, 19.5), "MW-2": (50.5, 19.5), "PB-1": (75.5, 19.5)}   # x, y (m)
MASS_KG, T_INJ = 5.0, 2.0                   # bromide mass (kg) released at a constant rate over the first 2 days
ALPHA_T_RATIO = 0.2                         # transverse / longitudinal dispersivity
T_CAL, T_PRED = 150.0, 300.0                # end of the test record; end of the predictive run (days)
DL = 0.5                                    # reporting limit, mg/L
NAMES = ["alpha_l", "porosity"]
LO, HI, START = [0.3, 0.15], [8.0, 0.45], [1.0, 0.25]
TOL = {"phi_min": ("rel", 0.03), "alpha_l_m": ("rel", 0.03), "porosity": ("rel", 0.02),
       "conc_pb1_day200_mg_per_L": ("rel", 0.05), "peak_conc_pb1_mg_per_L": ("rel", 0.07)}


def cell_of(x, y):
    """0-based (row, col) of the cell containing (x, y); x east of the west edge, y north of the south edge."""
    return NROW - 1 - int(y // DX), int(x // DX)


def load_inputs():
    k = np.loadtxt(INP / "k_field.csv", delimiter=",")
    assert k.shape == (NROW, NCOL)
    obs = np.genfromtxt(INP / "bromide.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    assert len(obs) == 58
    return k, obs


def forward(p, kfield, tag="run", horizon="cal", variant=None, refine_t=1, refine_x=1):
    """Returns {'time': t, 'MW-1': c(t), 'MW-2': c(t), 'PB-1': c(t)} at the ends of the time steps (mg/L)."""
    alpha_l, por = p
    fx = refine_x
    nrow, ncol, dx = NROW * fx, NCOL * fx, DX / fx
    ws = workspace(tag, HERE)
    sim = flopy.mf6.MFSimulation(sim_name="mca02", sim_ws=str(ws), exe_name=MF6)
    tend = T_CAL if horizon == "cal" else T_PRED
    # period 1: the 2 days of injection, 4 steps of 0.5 d; period 2: 1-day steps to the end
    perioddata = [(T_INJ, 4 * refine_t, 1.0), (tend - T_INJ, int(tend - T_INJ) * refine_t, 1.0)]
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=perioddata, time_units="DAYS")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, inner_dvclose=1e-9,
                                rcloserecord=[1e-8, "STRICT"], linear_acceleration="BICGSTAB", filename="f.ims")
    sim.register_ims_package(imsf, ["f"])
    kk = np.kron(kfield, np.ones((fx, fx)))
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfic(gwf, strt=H_WEST)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=kk, save_specific_discharge=True)
    chd = [((0, i, 0), H_WEST) for i in range(nrow)] + [((0, i, ncol - 1), H_EAST) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(gwf, saverecord=[("BUDGET", "LAST")], budget_filerecord="f.cbc")

    gwt = flopy.mf6.ModflowGwt(sim, modelname="c", save_flows=True)
    if variant == "default_ims":            # open choice: default closure (only BICGSTAB, which transport needs)
        imsc = flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB", filename="c.ims")
    else:
        # closure 1e-5 mg/L: the TVD limiter keeps tighter criteria from being met in some time steps (a 1e-7
        # criterion stopped one prediction run); the default 1e-3 changes the keys by less than 0.005 tol
        imsc = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-5, inner_dvclose=1e-6,
                                    rcloserecord=[1e-6, "STRICT"], outer_maximum=500, inner_maximum=200,
                                    linear_acceleration="BICGSTAB", filename="c.ims")
    sim.register_ims_package(imsc, ["c"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM" if variant == "adv_default" else "TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=alpha_l, ath1=ALPHA_T_RATIO * alpha_l,   # no molecular diffusion
                            xt3d_off=True if variant == "dsp_xt3d_off" else None)
    flopy.mf6.ModflowGwtmst(gwt, porosity=por)
    # mass source in the INJ cell: 5 kg over 2 days = 2500 g/d (model mass unit g, so concentration is g/m3 = mg/L)
    rate = MASS_KG * 1000.0 / T_INJ
    if variant == "mass_kg":
        rate = MASS_KG / T_INJ                      # trap: kg/d used with concentrations read as mg/L
    r, c = cell_of(*WELLS["INJ"])
    src = {0: [((0, r * fx + a, c * fx + b), rate / fx / fx) for a in range(fx) for b in range(fx)], 1: []}
    if variant == "src_persists":
        del src[1]                                  # trap: no second PERIOD block, the source keeps running
    flopy.mf6.ModflowGwtsrc(gwt, stress_period_data=src)
    flopy.mf6.ModflowGwtssm(gwt)                    # inflow across the western CHD carries no bromide
    cont = []
    for w in ("MW-1", "MW-2", "PB-1"):
        r, c = cell_of(*WELLS[w])
        for a in range(fx):
            for b in range(fx):
                cont.append((f"{w.replace('-', '')}_{a}{b}", "CONCENTRATION", (0, r * fx + a, c * fx + b)))
    flopy.mf6.ModflowUtlobs(gwt, continuous={"c_obs.csv": cont}, digits=12)
    flopy.mf6.ModflowGwtoc(gwt, saverecord=[("BUDGET", "LAST")], budget_filerecord="c.cbc")
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="c")
    sim.write_simulation(silent=True)
    run_mf6(ws)
    o = read_obs(ws / "c_obs.csv")
    out = {"time": o["TIME"]}
    for w in ("MW-1", "MW-2", "PB-1"):
        out[w] = np.mean([o[f"{w.replace('-', '')}_{a}{b}".upper()] for a in range(fx) for b in range(fx)], axis=0)
    return out


def at_times(sim, well, times):
    """Simulated concentration at the sample times (they coincide with time-step ends)."""
    idx = [int(np.argmin(np.abs(sim["time"] - t))) for t in times]
    assert np.allclose(sim["time"][idx], times, atol=1e-6)
    return sim[well][idx]


def make_resid(kfield, obs, variant=None, tag="cal", **kw):
    use = np.ones(len(obs), bool) if variant == "nondetects_used" else (obs["nd"] == 0)
    o = obs[use]

    def resid(p):
        s = forward(p, kfield, tag=tag, variant=variant, **kw)
        r = np.empty(len(o))
        for w in ("MW-1", "MW-2"):
            m = o["well"] == w
            r[m] = (o["conc_mg_L"][m] - at_times(s, w, o["day"][m])) / o["sd_mg_L"][m]
        return r

    return resid, int(use.sum())


def solve(variant=None, start=None, method="lsq", tag=None, verbose=False, **kw):
    kfield, obs = load_inputs()
    tag = tag or (variant or "ref")
    resid, nobs = make_resid(kfield, obs, variant=variant, tag=tag, **kw)
    fit = Fitter(resid, NAMES, LO, HI)
    # (the simplex check uses a looser stopping rule here: one run of this model takes about 5 s)
    res = fit.lsq(start or START) if method == "lsq" else fit.nelder_mead(start or START, xatol=1e-4, fatol=1e-6)
    p = [res["p"][n] for n in NAMES]
    pred = forward(p, kfield, tag=tag, horizon="pred", variant=variant, **kw)
    c200 = float(at_times(pred, "PB-1", [200.0])[0])
    ans = {"phi_min": res["phi"], "alpha_l_m": p[0], "porosity": p[1],
           "conc_pb1_day200_mg_per_L": c200, "peak_conc_pb1_mg_per_L": float(pred["PB-1"].max())}
    extra = {"nfev": fit.nfev, "nobs": nobs, "day_of_peak_pb1": float(pred["time"][int(np.argmax(pred["PB-1"]))]),
             "min_conc": float(min(pred[w].min() for w in ("MW-1", "MW-2", "PB-1")))}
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
