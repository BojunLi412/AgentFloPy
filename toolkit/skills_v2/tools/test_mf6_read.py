"""Tests for skills_v2/tools/mf6_read.py against the skills_v2 templates (MF6 6.8.1, flopy 3.11.0).

Each template is built with its own build() function (as regress_templates.py does) into a temp
folder and run. Every mf6_read function is compared with an INDEPENDENT reading done here: raw
flopy HeadFile / CellBudgetFile / OBS csv parsing plus a hand calculation (Thiem, Theis, streambed
and lakebed conductance, lake geometry, UZF water balance, Q x t). Sign conventions are checked on
gaining and losing cases (SFR single vs sft, LAK connections, MAW idle-well cross-flow).

Run:  PYTHONNOUSERSITE=1 python skills_v2/tools/test_mf6_read.py --exe .bin/mf6 [--keep DIR] [--only gwf,sfr]
Exit code 1 if any check fails.
"""
from __future__ import annotations

import argparse
import importlib.util
import math
import os
import shutil
import sys
import tempfile
import time
import traceback
from pathlib import Path

sys.dont_write_bytecode = True

import flopy  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent                                       # skills_v2
sys.path.insert(0, str(HERE))
import mf6_read as R  # noqa: E402

RESULTS: list[tuple[str, bool, str]] = []
EXE = "mf6"
BASE = Path(".")


# ------------------------------------------------------------------------------ helpers
def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""), flush=True)


def close(name, got, want, rtol=1e-9, atol=1e-12):
    got, want = np.asarray(got, float), np.asarray(want, float)
    ok = got.shape == want.shape and np.allclose(got, want, rtol=rtol, atol=atol, equal_nan=True)
    if got.size <= 4:
        det = f"got {np.array2string(got.ravel(), precision=8)} want {np.array2string(want.ravel(), precision=8)}"
    else:
        det = f"n={got.size} max|d|={np.nanmax(np.abs(got - want)) if got.shape == want.shape else 'shape'}"
    check(name, ok, det)


def raises(name, fn, exc=Exception, text=""):
    try:
        fn()
    except exc as e:
        check(name, text.lower() in str(e).lower(), f"raised: {str(e)[:110]}")
        return
    except Exception as e:  # wrong type
        check(name, False, f"raised {type(e).__name__}: {e}")
        return
    check(name, False, "no exception")


def tmpl(rel):
    p = ROOT / rel
    spec = importlib.util.spec_from_file_location("_t_" + p.stem, p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise RuntimeError("MF6 failed:\n" + "\n".join(buff[-20:]))
    return sim


def cbc(path):
    return flopy.utils.CellBudgetFile(str(path), precision="double")


def obs(path):
    import pandas as pd
    return pd.read_csv(path)


# ------------------------------------------------------------------------------ GWF (DIS)
def test_gwf():
    T = tmpl("gwf-builder/reference/gwf_template.py")
    # ---- steady well: value_at / icell / cellid / Thiem
    ws = BASE / "gwf_well"
    sim = run(T.build(ws, EXE, "well"))
    g = sim.get_model(T.GWF)
    mg = g.modelgrid
    grb, hds = ws / "gwf.dis.grb", ws / "gwf.hds"
    h = flopy.utils.HeadFile(str(hds)).get_data()[0]
    xc, yc = np.asarray(mg.xcellcenters), np.asarray(mg.ycellcenters)
    c = h.shape[0] // 2
    for (i, j) in ((c, c), (c, c + 5), (3, 7), (c - 9, c + 2)):
        close(f"gwf well: value_at at centre ({i},{j}) = raw head", R.value_at(hds, grb, xc[i, j], yc[i, j]), h[i, j])
    # bilinear by hand between four centres
    from scipy.interpolate import RegularGridInterpolator
    rgi = RegularGridInterpolator((yc[::-1, 0], xc[0]), h[::-1, :])
    for x, y in ((xc[c, c] + 13.0, yc[c, c] - 27.0), (xc[c, 4] + 0.3 * (xc[c, 5] - xc[c, 4]), yc[20, c] + 1.0)):
        close(f"gwf well: value_at ({x:.1f},{y:.1f}) = hand bilinear", R.value_at(hds, grb, x, y), rgi([y, x])[0])
    xw, yw = xc[c, c], yc[c, c]
    r_, c_ = mg.intersect(xw + 3, yw - 2)
    check("gwf well: icell = layer*nrow*ncol + r*ncol + c + 1",
          R.icell(grb, xw + 3, yw - 2) == r_ * mg.ncol + c_ + 1, f"{R.icell(grb, xw + 3, yw - 2)}")
    check("gwf well: cellid DIS = (layer, row, col)", R.cellid(grb, xw + 3, yw - 2) == (0, r_, c_),
          f"{R.cellid(grb, xw + 3, yw - 2)}")
    check("gwf well: cellid with z elevation", R.cellid(grb, xw, yw, z=5.0) == (0, c, c), f"{R.cellid(grb, xw, yw, z=5.0)}")
    # Thiem between 50 and 200 m (hand): s1 - s2 = |Q|/(2 pi T) ln(r2/r1)
    top = float(np.asarray(g.dis.top.get_data()).ravel()[0])
    bot = float(np.asarray(g.dis.botm.get_data()).ravel()[0])
    Tr = T.K * (top - bot)
    d = R.value_at(hds, grb, xw + 200, yw) - R.value_at(hds, grb, xw + 50, yw)
    close("gwf well: h(200)-h(50) vs Thiem (2 %)", d, abs(T.Q_WELL) / (2 * math.pi * Tr) * math.log(4), rtol=0.02)
    close("gwf well: budget_term WEL rate = Q (pumping < 0)", R.budget_term(ws / "gwf.cbc", "WEL"), T.Q_WELL)
    close("gwf well: budget_term CHD = -Q (inflow > 0)", R.budget_term(ws / "gwf.cbc", "CHD"), -T.Q_WELL, rtol=1e-6)
    close("gwf well: budget_term part=out", R.budget_term(ws / "gwf.cbc", "WEL", part="out"), -T.Q_WELL)
    close("gwf well: budget_term node filter", R.budget_term(ws / "gwf.cbc", "WEL", node=R.icell(grb, xw, yw)), T.Q_WELL)

    # ---- transient Theis: series_at / time_to_reach / drawdown_at / budget integration
    ws = BASE / "gwf_theis"
    sim = run(T.build(ws, EXE, "theis"))
    grb, hds = ws / "gwf.dis.grb", ws / "gwf.hds"
    hf = flopy.utils.HeadFile(str(hds))
    tt = np.array(hf.get_times())
    allh = hf.get_alldata()[:, 0]
    t, v = R.series_at(hds, grb, xw + 50, yw)
    close("gwf theis: series_at(r=50) = raw head column", v, allh[:, c, c + 5])
    close("gwf theis: series_at times = HeadFile times", t, tt)
    S = T.SS * (top - bot)
    from scipy.special import exp1
    u = 50.0**2 * S / (4 * Tr * tt[-1])
    s_theis = abs(T.Q_WELL) / (4 * math.pi * Tr) * exp1(u)
    close("gwf theis: H0 - h(50 m, t_end) vs Theis (3 %)", T.H0 - v[-1], s_theis, rtol=0.03)
    thr = T.H0 - 0.5
    k = int(np.argmax(v <= thr))
    t_hand = tt[k - 1] + (thr - v[k - 1]) * (tt[k] - tt[k - 1]) / (v[k] - v[k - 1])
    close("gwf theis: time_to_threshold(down) = hand interpolation", R.time_to_threshold(t, v, thr, "down"), t_hand)
    close("gwf theis: time_to_reach = hand interpolation", R.time_to_reach(hds, grb, xw + 50, yw, thr, text="HEAD"), t_hand)
    raises("gwf theis: time_to_threshold(up) on a falling head -> clear error",
           lambda: R.time_to_threshold(t, v, thr, "up"), ValueError, "never crossed")
    n = len(tt) - 1
    dd = R.drawdown_at(hds, grb, xw + 50, yw, t0=(0, 0), t1=(n, 0))
    close("gwf theis: drawdown_at = raw h(t0) - h(t1), + = head fell", dd, allh[0, c, c + 5] - allh[-1, c, c + 5])
    check("gwf theis: drawdown is positive for pumping", dd > 0, f"{dd:.4f}")
    close("gwf theis: value_at(time=) nearest saved", R.value_at(hds, grb, xw + 50, yw, time=tt[7] + 1e-4), allh[7, c, c + 5])
    close("gwf theis: budget_term WEL over [0, 1 d] = Q * 1 d", R.budget_term(ws / "gwf.cbc", "WEL", 0, T.PERLEN),
          T.Q_WELL * T.PERLEN)
    close("gwf theis: budget_term WEL over [0.2, 0.7] = Q * 0.5 d", R.budget_term(ws / "gwf.cbc", "WEL", 0.2, 0.7),
          T.Q_WELL * 0.5)
    close("gwf theis: budget_term WEL from .lst = Q * 1 d (printed digits)",
          R.budget_term(ws / "gwf.lst", "WEL", 0, T.PERLEN), T.Q_WELL * T.PERLEN, rtol=1e-4)
    b = ws / "gwf.cbc"
    tot = sum(R.budget_term(b, term, 0, T.PERLEN) for term in ("WEL", "CHD", "STO-SS"))
    check("gwf theis: WEL + CHD + STO-SS volumes balance (sign convention consistent)", abs(tot) < 1e-4 * 500,
          f"sum={tot:.3g} m3")
    close("gwf theis: STO-SS from storage = raw sum of imeth-1 array x delt",
          R.budget_term(b, "STO-SS", 0, T.PERLEN),
          sum(float(np.sum(a)) * dt for a, dt in zip(cbc(b).get_data(text="STO-SS"),
                                                     [r["delt"] for r in cbc(b).recordarray
                                                      if r["text"].decode().strip() == "STO-SS"])), rtol=1e-9)


# ------------------------------------------------------------------------------ GWT
def test_gwt():
    T = tmpl("gwt-builder/reference/gwt_template.py")
    ws = BASE / "gwt_chd_aux"
    run(T.build(ws, EXE, "chd_aux"))
    grb, ucn = ws / f"{T.GWF}.dis.grb", ws / f"{T.GWT}.ucn"
    cf = flopy.utils.HeadFile(str(ucn), text="CONCENTRATION")
    call = cf.get_alldata()[:, 0, 0, :]
    tt = np.array(cf.get_times())
    t, v = R.series_at(ucn, grb, 9.5, 0.5, text="CONCENTRATION")
    close("gwt: series_at(x=9.5) = raw ucn column 9", v, call[:, 9])
    close("gwt: value_at(x=10.0) = mean of columns 9, 10 (1D row)",
          R.value_at(ucn, grb, 10.0, 0.5, text="CONCENTRATION"), 0.5 * (call[-1, 9] + call[-1, 10]))
    k = int(np.argmax(v >= 0.5))
    t_hand = tt[k - 1] + (0.5 - v[k - 1]) * (tt[k] - tt[k - 1]) / (v[k] - v[k - 1])
    close("gwt: time_to_threshold(C=0.5) = hand interpolation", R.time_to_threshold(t, v, 0.5), t_hand)
    close("gwt: time_to_reach (legacy) = same", R.time_to_reach(ucn, grb, 9.5, 0.5, 0.5), t_hand)
    vel = T.K * (T.H_LEFT - T.H_RIGHT) / ((T.NCOL - 1) * T.DELR) / T.POROSITY
    close("gwt: t50 at 9.5 m ~ x/v (10 %)", t_hand, 9.5 / vel, rtol=0.10)
    # budget: mass in with CHD inflow = q_in * C0 * 60 d (hand, from the raw GWF budget)
    qin = float(cbc(ws / f"{T.GWF}.cbc").get_data(text="CHD")[-1]["q"].max())
    close("gwt: budget_term(.lst, CHD, SSM_CHD-1) over [0,60] = q_in*C0*60 (hand)",
          R.budget_term(ws / f"{T.GWT}.lst", "CHD", 0, T.PERLEN, package="SSM_CHD-1", part="in"),
          qin * T.C_SOURCE * T.PERLEN, rtol=1e-4)
    raises("gwt: budget_term integration on a BUDGET LAST file -> clear error",
           lambda: R.budget_term(ws / f"{T.GWT}.cbc", "SSM", 0, T.PERLEN), ValueError, "BUDGET ALL")
    raises("gwt: budget_term SSM per package on .cbc -> points to .lst",
           lambda: R.budget_term(ws / f"{T.GWT}.cbc", "SSM", package="CHD-1"), ValueError, ".lst")
    m_cbc = R.budget_term(ws / f"{T.GWT}.cbc", "SOURCE-SINK MIX", part="in")
    close("gwt: budget_term SOURCE-SINK MIX rate (cbc) = .lst total SSM rate in",
          m_cbc, R.budget_term(ws / f"{T.GWT}.lst", "CHD", package="SSM_CHD-1", part="in"), rtol=1e-4)

    # ---- pumped concentration: plume mode + a pumping WEL downstream of the plume
    ws = BASE / "gwt_plume_pump"
    sim = T.build(ws, EXE, "plume")
    gwf = sim.get_model(T.GWF)
    wcol = 40
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, 0, wcol), -0.3]], pname="WEL-1")
    run(sim)
    ucn = ws / f"{T.GWT}.ucn"
    c_last = flopy.utils.HeadFile(str(ucn), text="CONCENTRATION").get_data()[0, 0, wcol]
    cp = R.pumped_concentration(ws, package="WEL-1")
    close("gwt: pumped_concentration(WEL) = C of the well cell (hand)", cp, c_last, rtol=1e-8)
    check("gwt: pumped C is non-trivial (plume reached the well)", 1e-3 < cp < 1.0, f"{cp:.5f}")
    cp2 = R.pumped_concentration(ws / f"{T.GWT}.cbc", package="WEL-1", flow_cbc=ws / f"{T.GWF}.cbc")
    close("gwt: pumped_concentration from explicit files = same", cp2, cp)
    ws = BASE / "gwt_well_inject"
    run(T.build(ws, EXE, "well"))
    raises("gwt: pumped_concentration on an injection well -> clear error",
           lambda: R.pumped_concentration(ws, package="WEL-1"), ValueError, "extracts no water")


# ------------------------------------------------------------------------------ GWE
def test_gwe():
    T = tmpl("gwe-builder/reference/gwe_template.py")
    ws = BASE / "gwe_ic_pump"
    sim = T.build(ws, EXE, "ic_zone")
    gwf = sim.get_model(T.GWF)
    wcol, Q = 240, -2.0
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, 0, wcol), Q]], pname="WEL-1")
    run(sim)
    tf = flopy.utils.HeadFile(str(ws / f"{T.GWE}.ucn"), text="TEMPERATURE")
    T_cell = tf.get_data()[0, 0, wcol]
    tp = R.pumped_concentration(ws, package="WEL-1")
    close("gwe: pumped temperature(WEL) = T of the well cell (hand)", tp, T_cell, rtol=1e-8)
    check("gwe: pumped T is between ambient and the warm zone", T.T_AMB + 0.01 < tp < T.T_SRC, f"{tp:.4f} C")
    e_rate = R.budget_term(ws / f"{T.GWE}.lst", "WEL", package="SSM_WEL-1")
    close("gwe: .lst SSM_WEL-1 energy rate = Q*rho*c*T (hand)", e_rate, Q * T.RHO_W * T.C_W * T_cell, rtol=1e-4)
    grb = ws / f"{T.GWF}.dis.grb"
    xw = (wcol + 0.5) * T.DELR
    close("gwe: value_at(TEMPERATURE) at the well centre = raw", R.value_at(ws / f"{T.GWE}.ucn", grb, xw, 0.5,
                                                                             text="TEMPERATURE"), T_cell)


# ------------------------------------------------------------------------------ PRT
def test_prt():
    T = tmpl("prt-builder/reference/prt_template.py")
    ws = BASE / "prt_capture"
    pws = T.build_and_run(ws, EXE, "capture", "fmi")
    grb = ws / "gwf" / f"{T.GWF}.dis.grb"
    mg = flopy.mf6.utils.MfGrdFile(str(grb)).modelgrid
    lay, r, c = mg.intersect(*T.WELL_XY, 5.0)
    ic = R.icell(grb, *T.WELL_XY, layer=int(lay))
    check("prt: icell(well) = raw lay*nrow*ncol + r*ncol + c + 1", ic == lay * mg.nrow * mg.ncol + r * mg.ncol + c + 1,
          f"{ic}")
    trk = np.genfromtxt(pws / f"{T.PRT}.trk.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    ep = trk[trk["ireason"] == 3]
    n_hand = int(np.sum(ep["icell"] == ic))
    n = R.particles_ending_in(pws / f"{T.PRT}.trk.csv", [ic])
    check("prt: particles_ending_in(well cell) = raw count of end points", n == n_hand, f"{n} vs {n_hand}")
    check("prt: captured = stop-zone terminations (istatus 6)", n == int(np.sum(ep["istatus"] == 6)),
          f"{n} of {len(ep)}")


# ------------------------------------------------------------------------------ MAW
def _maw_gwt(sim, gwf, mwt: bool):
    """Add a GWT model (IC C = (col/(n-1))^2) to a MAW flow model, with or without MWT."""
    dis = gwf.dis
    nlay, nrow, ncol = dis.nlay.get_data(), dis.nrow.get_data(), dis.ncol.get_data()
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwt.ims", complexity="SIMPLE", linear_acceleration="BICGSTAB",
                               outer_dvclose=1e-9, inner_dvclose=1e-10)
    sim.register_ims_package(ims, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=nrow, ncol=ncol, delr=dis.delr.get_data(), delc=dis.delc.get_data(),
                            top=dis.top.get_data(), botm=dis.botm.get_data())
    strt = np.broadcast_to((np.arange(ncol) / (ncol - 1.0)) ** 2, (nlay, nrow, ncol)).copy()
    flopy.mf6.ModflowGwtic(gwt, strt=strt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25)
    flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM")
    flopy.mf6.ModflowGwtssm(gwt)
    if mwt:
        flopy.mf6.ModflowGwtmwt(gwt, pname="MWT-1", flow_package_name="MAW-1", packagedata=[(0, 0.25)],
                                save_flows=True, concentration_filerecord="gwt.mwt.ucn",
                                budget_filerecord="gwt.mwt.cbc")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=gwf.name, exgmnameb="gwt")
    return gwt


def test_maw():
    T = tmpl("maw-builder/reference/maw_template.py")
    # ---- thiem: bore head vs cell head vs Thiem
    ws = BASE / "maw_thiem"
    sim = run(T.build(ws, EXE, "thiem"))
    gwf = sim.get_model(T.GWF)
    grb, hds = ws / f"{T.GWF}.dis.grb", ws / f"{T.GWF}.hds"
    hw_raw = flopy.utils.HeadFile(str(ws / f"{T.GWF}.maw.hds"), text="HEAD").get_alldata()[-1].ravel()[0]
    hw = R.maw_head(ws)
    close("maw thiem: maw_head(ws) = raw MAW head file", hw, hw_raw)
    close("maw thiem: maw_head(obs csv, PW1_HEAD) = same", R.maw_head(ws / f"{T.GWF}.maw.obs.csv", column="PW1_HEAD"), hw)
    mg = gwf.modelgrid
    c = mg.nrow // 2
    xw, yw = np.asarray(mg.xcellcenters)[c, c], np.asarray(mg.ycellcenters)[c, c]
    h_cell = R.value_at(hds, grb, xw, yw)
    check("maw thiem: bore head < cell head (P1: gwf.hds is not the bore head)", hw < h_cell - 1.0,
          f"bore {hw:.4f} cell {h_cell:.4f}")
    Tr = T.K * 10.0
    h50 = R.value_at(hds, grb, xw + 50, yw)
    thiem = h50 - abs(T.Q_WELL) / (2 * math.pi * Tr) * math.log(50 / T.RW)
    close("maw thiem: bore head vs Thiem from h(50 m) to r_w (0.01 m)", hw, thiem, atol=0.01, rtol=0)
    mf = R.maw_flows(ws)
    close("maw thiem: maw_flows rate = requested Q (delivered)", mf["rate"], T.Q_WELL)
    close("maw thiem: q_from_aquifer = -rate (steady, + = aquifer -> well)", mf["q_from_aquifer"], -T.Q_WELL, rtol=1e-6)
    gq = cbc(ws / f"{T.GWF}.cbc").get_data(text="MAW")[-1]
    close("maw thiem: q_conn = -(GWF budget MAW term) (raw)", mf["q_conn"], -gq["q"])
    check("maw thiem: connection cellid", mf["cellid"] == [(0, c, c)], f"{mf['cellid']}")
    raises("maw thiem: well=0 -> 1-based error", lambda: R.maw_head(ws, well=0), ValueError, "1-BASED")
    raises("maw thiem: well=2 of 1 -> error", lambda: R.maw_head(ws, well=2), ValueError, "does not exist")

    # ---- multilayer: idle-well cross-flow (gaining + losing connection), then pumping
    ws = BASE / "maw_multilayer"
    run(T.build(ws, EXE, "multilayer"))
    hf = flopy.utils.HeadFile(str(ws / f"{T.GWF}.hds"))
    raw = cbc(ws / f"{T.GWF}.maw.cbc")
    for per, tsel in ((0, 1.0), (1, 2.0)):
        mf = R.maw_flows(ws, time=tsel)
        hw = R.maw_head(ws, time=tsel)
        h = hf.get_data(totim=tsel).ravel()
        dh = h[mf["node"] - 1] - hw
        check(f"maw multilayer t={tsel:g}: sign(q_conn) = sign(h_cell - h_bore) per connection (hand)",
              np.all(np.sign(mf["q_conn"]) == np.sign(dh)), f"q={np.round(mf['q_conn'], 3)} dh={np.round(dh, 3)}")
        g = raw.get_data(text="GWF", totim=tsel)[0]
        close(f"maw multilayer t={tsel:g}: q_conn = raw MAW budget GWF", mf["q_conn"], g["q"])
        close(f"maw multilayer t={tsel:g}: sum(q_conn) + rate = 0 (steady)", mf["q_from_aquifer"] + mf["rate"], 0.0,
              atol=1e-5)
    mf = R.maw_flows(ws, time=1.0)
    check("maw multilayer idle: layer 1 -> well (+) and well -> layer 3 (-)", mf["q_conn"][0] > 1 and mf["q_conn"][1] < -1,
          f"{np.round(mf['q_conn'], 3)}; layers {[x[0] for x in mf['cellid']]}")
    o = obs(ws / f"{T.GWF}.maw.obs.csv")
    close("maw multilayer: q_conn = OBS 'maw' columns (both + = aquifer -> well)",
          np.array([R.maw_flows(ws, time=t)["q_conn"] for t in (1.0, 2.0)]), o[["PW1_C1", "PW1_C2"]].to_numpy(), rtol=1e-8)
    ts, hs = R.maw_head(ws, time="all")
    close("maw multilayer: maw_head(time='all') = OBS head", hs, o["PW1_HEAD"].to_numpy(), rtol=1e-9)

    # ---- pumped concentration: MAW through SSM (no MWT), and with MWT
    for mwt in (False, True):
        ws = BASE / f"maw_gwt_{'mwt' if mwt else 'ssm'}"
        sim = T.build(ws, EXE, "thiem")
        gwf = sim.get_model(T.GWF)
        _maw_gwt(sim, gwf, mwt)
        run(sim)
        cp = R.pumped_concentration(ws, package="MAW-1")
        if not mwt:
            c_cell = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION").get_data()[0, c, c]
            close("maw + GWT (SSM, no MWT): pumped C = C of the connected cell (hand)", cp, c_cell, rtol=1e-8)
        else:
            c_well = flopy.utils.HeadFile(str(ws / "gwt.mwt.ucn"), text="CONCENTRATION").get_data().ravel()[0]
            close("maw + MWT: pumped C = MWT concentration file (raw)", cp, c_well, rtol=1e-10)
            m_rate = cbc(ws / "gwt.mwt.cbc").get_data(text="RATE")[-1]["q"][0]
            v_rate = cbc(ws / f"{T.GWF}.maw.cbc").get_data(text="RATE")[-1]["q"][0]
            close("maw + MWT: pumped C = MWT RATE mass / MAW RATE volume (hand)", cp, m_rate / v_rate, rtol=1e-6)
            check("maw + MWT: well C non-trivial", 0.01 < cp < 1, f"{cp:.5f}")


# ------------------------------------------------------------------------------ SFR
def test_sfr():
    T = tmpl("sfr-builder/reference/sfr_template.py")
    C = T.RHK * T.RWID * T.DELC_X / T.RBTH                     # streambed conductance per reach, m2/d
    rbot = T.RTP_X - T.RBTH
    for mode, kind in (("single", "losing"), ("sft", "gaining")):
        ws = BASE / f"sfr_{mode}"
        sim = run(T.build(ws, EXE, mode))
        mg = sim.get_model(T.GWF).modelgrid
        nre = 1 if mode == "single" else 5
        h = flopy.utils.HeadFile(str(ws / f"{T.GWF}.hds")).get_data().ravel()
        stg_raw = flopy.utils.HeadFile(str(ws / f"{T.GWF}.sfr.stg"), text="STAGE").get_data().ravel()
        stg = R.sfr_stage(ws)
        close(f"sfr {mode}: sfr_stage = raw stage file", stg, stg_raw)
        g = cbc(ws / f"{T.GWF}.sfr.cbc").get_data(text="GWF")[-1]
        cells = g["node2"]
        hand = C * (np.maximum(h[cells - 1], rbot) - stg)           # + = aquifer -> stream
        each = R.sfr_leakage(ws, reach="each")
        close(f"sfr {mode}: sfr_leakage per reach = C*(max(h, rbot) - stage) (hand, 1e-4)", each, hand, rtol=1e-4)
        tot = R.sfr_leakage(ws)
        check(f"sfr {mode} ({kind}): sign into='stream' {'< 0' if kind == 'losing' else '> 0'}",
              tot < 0 if kind == "losing" else tot > 0, f"{tot:.4f} m3/d")
        close(f"sfr {mode}: into='aquifer' = -into='stream'", R.sfr_leakage(ws, into="aquifer"), -tot)
        gw = cbc(ws / f"{T.GWF}.cbc").get_data(text="SFR")[-1]["q"].sum()
        close(f"sfr {mode}: into='aquifer' = GWF model budget SFR (raw, solver tol 1e-4)",
              R.sfr_leakage(ws, into="aquifer"), gw, rtol=1e-4)
        o = obs(ws / f"{T.GWF}.sfr.obs.csv")
        close(f"sfr {mode}: OBS 'sfr' reach 1 (+ = loses) -> into='stream' via csv",
              R.sfr_leakage(ws / f"{T.GWF}.sfr.obs.csv", column="LEAK1"), each[0], rtol=1e-9)
        close(f"sfr {mode}: OBS 'sfr' raw = -(reach 1 into='stream')", o["LEAK1"].iloc[-1], -each[0], rtol=1e-9)
        close(f"sfr {mode}: sfr_leakage(reach=1) = each[0]", R.sfr_leakage(ws, reach=1), each[0])
        close(f"sfr {mode}: sfr_stage(obs STAGE1) = stage reach 1", R.sfr_stage(ws / f"{T.GWF}.sfr.obs.csv", column="STAGE1"),
              stg[0], rtol=1e-6)
        # flow: inflow + cumulative gains (hand mass balance, steady, no rain/evap)
        flows = np.array([R.sfr_flow(ws, r) for r in range(1, nre + 1)])
        close(f"sfr {mode}: sfr_flow(reach k) = INFLOW + sum of gains to k (hand)", flows, T.Q_IN + np.cumsum(each),
              rtol=1e-9)
        close(f"sfr {mode}: sfr_flow(outlet) = -OBS downstream-flow", flows[-1], -o["DSFLOW"].iloc[-1], rtol=1e-12)
        close(f"sfr {mode}: sfr_flow(obs csv DSFLOW) positive", R.sfr_flow(ws / f"{T.GWF}.sfr.obs.csv", nre, column="DSFLOW"),
              flows[-1], rtol=1e-12)
        raises(f"sfr {mode}: reach 0 -> 1-based error", lambda: R.sfr_stage(ws, reach=0), ValueError, "1-BASED")
        raises(f"sfr {mode}: wrong OBS type -> error",
               lambda: R.sfr_leakage(ws / f"{T.GWF}.sfr.obs.csv", column="STAGE1"), ValueError, "not SFR leakage")
        del mg

    # ---- network: confluence + diversion
    ws = BASE / "sfr_network"
    run(T.build(ws, EXE, "network"))
    o = obs(ws / f"{T.GWF}.sfr.obs.csv").iloc[-1]
    q11 = R.sfr_flow(ws, 11)
    jaf = cbc(ws / f"{T.GWF}.sfr.cbc").get_data(text="FLOW-JA-FACE")[-1]
    raw_div = -jaf["q"][(jaf["node"] == 11) & (jaf["node2"] == 17)].sum()
    close("sfr network: sfr_flow(11, to=17) = diversion 20000 (hand)", R.sfr_flow(ws, 11, to=17), 20000.0, rtol=1e-9)
    close("sfr network: diversion = raw FLOW-JA-FACE 11->17", R.sfr_flow(ws, 11, to=17), raw_div)
    close("sfr network: main stem + diversion = total out of reach 11", R.sfr_flow(ws, 11, to=12) + 20000.0, q11)
    close("sfr network: OBS 'outflow' at 11 is NEGATIVE: -outflow = sfr_flow(11)", -o["DIV"], q11, rtol=1e-9)
    close("sfr network: sfr_flow(obs csv 'outflow') positive", R.sfr_flow(ws / f"{T.GWF}.sfr.obs.csv", 11, column="DIV"),
          q11, rtol=1e-9)
    close("sfr network: confluence: upstream-flow(9) = flow(5 -> 9) + flow(8 -> 9)",
          o["CONF_IN"], R.sfr_flow(ws, 5, to=9) + R.sfr_flow(ws, 8, to=9), rtol=1e-9)
    close("sfr network: sfr_flow(16 outlet) = -OBS downstream-flow", R.sfr_flow(ws, 16), -o["DSF_MAIN"], rtol=1e-12)

    # ---- depletion: baseline then pumping
    ws = BASE / "sfr_depletion"
    run(T.build(ws, EXE, "depletion"))
    t, la = R.sfr_leakage(ws, into="aquifer", time="all")
    o = obs(ws / f"{T.GWF}.sfr.obs.csv")
    close("sfr depletion: into='aquifer' series = OBS 'sfr' boundname sum (+ = loses)", la, o["LEAK_ALL"].to_numpy(),
          rtol=1e-9, atol=1e-9)
    gq = np.array([d["q"].sum() for d in cbc(ws / f"{T.GWF}.cbc").get_data(text="SFR")])
    close("sfr depletion: into='aquifer' = raw GWF model budget SFR (solver tol)", la, gq, rtol=1e-3, atol=0.05)
    dep = (la - la[0]) / abs(T.Q_WELL)
    check("sfr depletion: depletion fraction rises 0 -> (0, 1)", 0 < dep[-1] < 1 and np.all(np.diff(dep[1:]) > -1e-6),
          f"final {dep[-1]:.3f}")
    close("sfr depletion: budget_term WEL over pumping period = Q * 20 d", R.budget_term(ws / f"{T.GWF}.cbc", "WEL", 1.0,
                                                                                        1.0 + T.PER_PUMP),
          T.Q_WELL * T.PER_PUMP, rtol=1e-9)


# ------------------------------------------------------------------------------ LAK
def test_lak():
    T = tmpl("lak-builder/reference/lak_template.py")
    ws = BASE / "lak_transient"
    run(T.build(ws, EXE, "transient"))
    st_raw = flopy.utils.HeadFile(str(ws / f"{T.GWF}.lak.stg"), text="STAGE").get_alldata().ravel()
    t, st = R.lak_stage(ws, time="all")
    close("lak: lak_stage = raw stage file", st, st_raw)
    o = obs(ws / f"{T.GWF}.lak.obs.csv")
    close("lak: lak_stage = OBS stage", st, o["STAGE"].to_numpy(), rtol=1e-9)
    area = len(T.LAKE_CELLS) * T.DELR * T.DELC
    t, vol = R.lak_volume(ws, time="all")
    close("lak: lak_volume = area*(stage - bottom) (hand, no lake table)", vol, area * (st - T.TOP), rtol=1e-9)
    close("lak: lak_volume = OBS volume", vol, o["VOLUME"].to_numpy(), rtol=1e-9)
    close("lak: lak_volume(obs csv)", R.lak_volume(ws / f"{T.GWF}.lak.obs.csv", column="VOLUME"), vol[-1], rtol=1e-12)
    # per connection: C*(max(h, bottom) - stage), C = A/(1/bedleak + 0.5*b/K33)  (hand)
    Cc = T.DELR * T.DELC / (1.0 / T.BEDLEAK + 0.5 * (T.TOP - T.BOTM[0]) / T.K33)
    hf = flopy.utils.HeadFile(str(ws / f"{T.GWF}.hds"))
    for tsel in (60.0, 120.0):
        nodes, q = R.lak_exchange(ws, time=tsel, per_connection=True)
        h = hf.get_data(totim=tsel).ravel()[nodes - 1]
        s = R.lak_stage(ws, time=tsel)
        close(f"lak t={tsel:g}: per-connection exchange = C*(max(h,bottom) - stage) (hand)", q,
              Cc * (np.maximum(h, T.TOP) - s), rtol=1e-6, atol=1e-6)
        check(f"lak t={tsel:g}: both gaining (+) and losing (-) connections present", (q > 0).any() and (q < 0).any(),
              f"{(q > 0).sum()} gain, {(q < 0).sum()} lose")
    ex_l = R.lak_exchange(ws, time="all")[1]
    ex_a = R.lak_exchange(ws, time="all", into="aquifer")[1]
    close("lak: into='aquifer' = GWF model budget LAK (raw)", ex_a,
          [d["q"].sum() for d in cbc(ws / f"{T.GWF}.cbc").get_data(text="LAK")], rtol=1e-9)
    close("lak: into='aquifer' = OBS 'lak' (+ = lake -> aquifer)", ex_a, o["TO_AQUIFER"].to_numpy(), rtol=1e-9)
    close("lak: into='lake' = -into='aquifer'", ex_l, -ex_a)
    close("lak: lak_exchange(obs csv) into='lake'", R.lak_exchange(ws / f"{T.GWF}.lak.obs.csv", column="TO_AQUIFER"),
          ex_l[-1], rtol=1e-9)
    check("lak: wet period the lake leaks (into='lake' < 0), dry period it gains (> 0)", ex_l[29] < 0 < ex_l[-1],
          f"t=60: {ex_l[29]:.2f}, t=120: {ex_l[-1]:.2f}")
    # lake water balance over the dry period: dV = P - E + runoff - withdrawal + exchange (budget_term, hand)
    lb = ws / f"{T.GWF}.lak.bud"
    dv = vol[-1] - vol[29]
    terms = sum(R.budget_term(lb, term, 60.0, 120.0) for term in ("RAINFALL", "EVAPORATION", "RUNOFF", "WITHDRAWAL",
                                                                  "EXT-INFLOW", "EXT-OUTFLOW", "GWF"))
    close("lak: dV over [60,120] = sum of lake budget terms (budget_term; LAK solver tol 1e-4)", dv, terms, rtol=1e-4)
    close("lak: dV = -STORAGE term (+ STORAGE = released from lake)", dv, -R.budget_term(lb, "STORAGE", 60.0, 120.0),
          rtol=1e-6)
    close("lak: WITHDRAWAL over dry period = -100 m3/d * 60 d (hand)", R.budget_term(lb, "WITHDRAWAL", 60.0, 120.0),
          -T.WITHDRAWAL * 60.0, rtol=1e-9)
    close("lak: .lst LAK-1 table GWF rate = budget file GWF", R.budget_term(ws / f"{T.GWF}.lst", "GWF", table="LAK-1"),
          ex_l[-1], rtol=1e-4)


# ------------------------------------------------------------------------------ UZF
def test_uzf():
    T = tmpl("uzf-builder/reference/uzf_template.py")
    ws = BASE / "uzf_column"
    run(T.build(ws, EXE, "column"))
    gb, ub = cbc(ws / f"{T.GWF}.cbc"), cbc(ws / f"{T.GWF}.uzf.cbc")
    delt = np.array([r["delt"] for r in gb.recordarray if r["text"].decode().strip() == "UZF-GWRCH"])
    raw_rch = np.array([d["q"].sum() for d in gb.get_data(text="UZF-GWRCH")])
    V = R.uzf_recharge(ws, t0=0, t1=T.PERLEN_C)
    close("uzf column: infiltration over 1500 d = finf*1500*1 m2 = 3.0 (hand)", V["infiltration"], T.FINF_C * T.PERLEN_C)
    close("uzf column: gwrch volume = raw sum(UZF-GWRCH*delt)", V["gwrch"], float(np.sum(raw_rch * delt)))
    close("uzf column: gwrch = -UZF budget GWF term (P15)", V["gwrch"],
          -float(np.sum([d["q"].sum() for d in ub.get_data(text="GWF")] * delt)), rtol=1e-9)
    close("uzf column: infiltration - rejected - uzet = gwrch + UZ storage gain (hand balance)",
          V["infiltration"] - V["rejected"] - V["uzet"], V["gwrch"] + V["uz_storage_increase"], rtol=1e-6)
    check("uzf column: gwrch (recharge) is far below infiltration (P15)", V["gwrch"] < 0.5 * V["infiltration"],
          f"{V['gwrch']:.4f} of {V['infiltration']:.4f} m3")
    close("uzf column: budget_term(cbc, UZF-GWRCH, 0, 1500) = gwrch", R.budget_term(ws / f"{T.GWF}.cbc", "UZF-GWRCH", 0,
                                                                                    T.PERLEN_C), V["gwrch"])
    s = R.uzf_recharge(ws, time="all")
    close("uzf column: gwrch rate series = raw UZF-GWRCH", s["gwrch"], raw_rch)
    t_arr = R.time_to_threshold(s["time"], s["gwrch"], 0.5 * T.FINF_C)
    ka = T.kinematic_arrival(T.FINF_C, T.TOP_C - T.WT_C)
    close("uzf column: time_to_threshold(recharge = finf/2) vs kinematic wave (2 %)", t_arr, ka, rtol=0.02)
    last = R.uzf_recharge(ws)
    close("uzf column: last-step recharge = finf (steady arrival)", last["gwrch"], T.FINF_C, rtol=1e-6)
    close("uzf column: cells=[1] infiltration = all (only the top cell has landflag)",
          R.uzf_recharge(ws, cells=[1])["infiltration"], last["infiltration"])
    close("uzf column: cells=[1] gwrch = 0 (water table is in cell 9)", R.uzf_recharge(ws, cells=[1])["gwrch"], 0.0)
    close("uzf column: uzf budget file only (no gwf_cbc) gwrch", R.uzf_recharge(ws / f"{T.GWF}.uzf.cbc")["gwrch"],
          last["gwrch"], rtol=1e-9)

    ws = BASE / "uzf_et"
    run(T.build(ws, EXE, "et"))
    V = R.uzf_recharge(ws, t0=0, t1=T.PERLEN_E)
    close("uzf et: uzet + gwet = PET*365 (hand, P9)", V["uzet"] + V["gwet"], T.PET_E * T.PERLEN_E, rtol=1e-6)
    close("uzf et: gwet = -raw UZF-GWET volume", V["gwet"],
          -float(np.sum([d["q"].sum() for d in cbc(ws / f"{T.GWF}.cbc").get_data(text="UZF-GWET")]) * T.PERLEN_E / T.NSTP_E))
    close("uzf et: net_recharge = gwrch - gwet", V["net_recharge"], V["gwrch"] - V["gwet"])
    check("uzf et: groundwater ET exceeds recharge -> net recharge < 0", V["net_recharge"] < 0, f"{V['net_recharge']:.4f}")


# ------------------------------------------------------------------------------ DISV
def test_disv():
    T = tmpl("disv-builder/reference/disv_template.py")
    sys.path.insert(0, str(ROOT / "disv-builder"))
    import tools_disv as D
    ws = BASE / "disv_refined"
    ws.mkdir(parents=True, exist_ok=True)
    run(T.build_refined(ws, EXE, True, "gridgen"))
    grb, hds = ws / f"{T.GWF}.disv.grb", ws / f"{T.GWF}.hds"
    mg = flopy.mf6.utils.MfGrdFile(str(grb)).modelgrid
    h = flopy.utils.HeadFile(str(hds)).get_data().ravel()
    xc, yc = np.asarray(mg.xcellcenters), np.asarray(mg.ycellcenters)
    rng = np.random.default_rng(1)
    for ic in rng.choice(mg.ncpl, 5, replace=False):
        close(f"disv: value_at at centre of icell2d {ic} = raw head", R.value_at(hds, grb, xc[ic], yc[ic]), h[ic],
              rtol=1e-12)
    pts = rng.uniform(50, 1950, (8, 2))
    close("disv: value_at = tools_disv.value_at at 8 random points (merged interpolation)",
          [R.value_at(hds, grb, x, y) for x, y in pts], [D.value_at(hds, grb, x, y) for x, y in pts], rtol=1e-12)
    xw, yw = T.R_WELL
    ic = int(mg.intersect(xw + 3, yw + 2))
    check("disv: icell = icell2d + 1 (layer 0)", R.icell(grb, xw + 3, yw + 2) == ic + 1, f"{R.icell(grb, xw + 3, yw + 2)}")
    check("disv: icell = tools_disv.icell", R.icell(grb, 300.0, 1700.0) == D.icell(grb, 300.0, 1700.0))
    check("disv: cellid = (layer, icell2d)", R.cellid(grb, xw + 3, yw + 2) == (0, ic), f"{R.cellid(grb, xw + 3, yw + 2)}")
    check("disv: cellid(z=) = tools_disv.cellid(z=)", R.cellid(grb, 300.0, 1700.0, z=5.0) == D.cellid(grb, 300.0, 1700.0, z=5.0))
    Tr = T.K * (T.TOP - T.BOT)
    d = R.value_at(hds, grb, xw + 200, yw) - R.value_at(hds, grb, xw + 100, yw)
    close("disv: h(200)-h(100) vs Thiem |Q|/(2 pi T) ln 2 (3 %)", d, abs(T.Q_WELL) / (2 * math.pi * Tr) * math.log(2),
          rtol=0.03)
    t, v = R.series_at(hds, grb, xw + 100, yw)
    close("disv: series_at = value_at (single record)", v, [R.value_at(hds, grb, xw + 100, yw)])
    close("disv: drawdown_at(t0 = t1) = 0", R.drawdown_at(hds, grb, xw + 100, yw, (0, 0), (0, 0)), 0.0)
    close("disv: budget_term WEL = Q", R.budget_term(ws / f"{T.GWF}.cbc", "WEL"), T.Q_WELL)


# ------------------------------------------------------------------------------ merged wave-2 readers
def _load_file(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m                      # dataclasses need the module registered
    spec.loader.exec_module(m)
    return m


def _cli(template, ws, *args):
    """Run a template script as a user would: python template --ws WS --exe EXE ARGS."""
    import os
    import subprocess
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1")
    r = subprocess.run([sys.executable, str(template), "--ws", str(ws), "--exe", EXE, *args],
                       capture_output=True, text=True, env=env)
    if r.returncode != 0:
        raise RuntimeError(f"{template.name} {' '.join(args)} failed:\n{r.stdout[-800:]}{r.stderr[-800:]}")
    return Path(ws)


def _collect(prefix, fn, *args):
    """Run a skill's own reader test that prints [PASS]/[FAIL] lines; record each line as a check."""
    import contextlib
    import io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = fn(*args)
    n = 0
    for line in buf.getvalue().splitlines():
        if line.startswith("[PASS]") or line.startswith("[FAIL]"):
            n += 1
            check(f"{prefix}: {line[7:].strip()[:110]}", line.startswith("[PASS]"))
    check(f"{prefix}: reader test ran ({n} checks, exit code {rc})", rc in (0, None) and n > 0)


def test_gwe_adv():
    """feature_temperature / feature_energy: the gwe-adv-builder reader tests (tools_gwe_adv.run_tests),
    which compare with the raw TEMPERATURE file, rho c Q T, pumped_concentration and gwe.ucn."""
    T = tmpl("gwe-adv-builder/reference/gwe_adv_template.py")
    root = BASE / "gwe_adv"
    for mode in ("sfe", "lke", "mwe", "uze"):
        run(T.build(root / mode, EXE, mode))
    sys.path.insert(0, str(ROOT / "gwe-adv-builder" / "scripts"))
    import tools_gwe_adv as G
    check("gwe-adv: tools_gwe_adv re-exports mf6_read", G.feature_temperature is R.feature_temperature
          and G.feature_energy is R.feature_energy)
    for name, ok, info in G.run_tests(root):
        check(f"gwe-adv {name}", ok, info)
    t, v = R.feature_temperature(root / "sfe", 5, time="all")
    raw = flopy.utils.HeadFile(str(root / "sfe" / "gwe.sfe.bin"), text="TEMPERATURE").get_alldata()
    close("gwe-adv: feature_temperature(time='all') = raw reach 5 column", v, raw.reshape(len(t), -1)[:, 4])
    e = R.feature_energy(root / "sfe", "STRMBD-COND")
    d = cbc(root / "sfe" / "gwe.sfe.cbc").get_data(text="STRMBD-COND")[-1]
    close("gwe-adv: feature_energy(STRMBD-COND) = raw sum, + = into the stream", e, float(np.sum(d["q"])))


def test_mvr():
    """mvr_rates / mvr_total: the mvr-builder reader tests (tools_mvr --test): FACTOR x rate, volumes over
    [t0, t1], every step, MVT mass = Q C, MVE energy = Q rho c T, and the empty-pair-record trap (P8)."""
    sys.path.insert(0, str(ROOT / "mvr-builder"))
    import tools_mvr as M
    check("mvr: tools_mvr re-exports mf6_read", M.mvr_rates is R.mvr_rates and M.mvr_total is R.mvr_total)
    _collect("mvr", M._test, EXE)


def test_hfb():
    """hfb_flows / read_hfb: hfb-builder test_tools_hfb.py (series q = dH/(L/K + 1/hydchr), sign, duplicate
    faces, negative hydchr, Picard/Newton, period carry-over, staircase placing)."""
    sys.path.insert(0, str(ROOT / "hfb-builder"))
    H = _load_file(ROOT / "hfb-builder" / "test_tools_hfb.py", "_test_tools_hfb")
    check("hfb: tools_hfb re-exports mf6_read", H.hfb_flows is R.hfb_flows and H.read_hfb is R.read_hfb)
    argv = sys.argv
    sys.argv = ["test_tools_hfb.py", "--exe", EXE, "--root", str(BASE / "hfb")]
    try:
        H.RES.clear()
        _collect("hfb", H.main)
    finally:
        sys.argv = argv


def test_ist():
    """immobile_concentration / mass_inventory / ist_budget / src_expected_mass: the ist-builder selftest
    reader tests (raw CIM file, WEL mass in, IST budget csv integral, rate x time = budget_term)."""
    tpl = ROOT / "ist-builder" / "reference" / "ist_template.py"
    built = {}
    for mode in ("pulse", "sorbdecay", "src"):
        built[("--mode", mode)] = _cli(tpl, BASE / "ist" / mode, "--mode", mode)
    S = _load_file(ROOT / "ist-builder" / "scripts" / "selftest.py", "_ist_selftest")
    S.reader_tests(BASE / "ist", built, lambda good, name, info="": check(f"ist: {name}", good, info))
    import tools_ist as TI
    check("ist: tools_ist re-exports mf6_read", TI.mass_inventory is R.mass_inventory
          and TI.immobile_concentration is R.immobile_concentration and TI.ist_budget is R.ist_budget)
    ws = built[("--mode", "pulse")]
    t, a = R.immobile_concentration(ws, time="all")
    raw = flopy.utils.HeadFile(str(ws / "trans.cim"), text="CIM").get_alldata()
    close("ist: immobile_concentration(time='all') = raw CIM records", a, raw)
    inv0 = R.mass_inventory(ws, initial=True)
    check("ist: mass_inventory(initial=True) of a clean column is 0", inv0["total"] == 0.0, f"{inv0['total']}")


def test_csub():
    """csub_compaction / land_subsidence / interbed_compaction / csub_storage / terzaghi_*: the csub-builder
    reader tests (tools_csub --test): raw compaction files, zdisplacement = column sum, storage volume =
    sum(area x compaction), OBS columns, Terzaghi."""
    sys.path.insert(0, str(ROOT / "csub-builder"))
    import tools_csub as C
    check("csub: tools_csub re-exports mf6_read", C.land_subsidence is R.land_subsidence
          and C.csub_storage is R.csub_storage)
    _collect("csub", C._test, EXE, str(BASE / "csub"))


def test_disu():
    """DISU routing of value_at / series_at / drawdown_at / icell / cellid (from tools_disu) vs the DIS twin,
    and the regression for cellid(layer=k) on DISU (it returned the silent 2-tuple (k, node))."""
    tpl = ROOT / "disu-builder" / "reference" / "disu_template.py"
    T = tmpl("disu-builder/reference/disu_template.py")
    ws = _cli(tpl, BASE / "disu_dis2disu", "--mode", "dis2disu")
    wp = _cli(tpl, BASE / "disu_pinchout", "--mode", "pinchout")
    sys.path.insert(0, str(ROOT / "disu-builder"))
    import tools_disu as TU
    pts = [(625.0, 375.0, 2), (25.0, 25.0, 0), (1025.0, 725.0, 1), (475.0, 375.0, 0)]
    for name, ok, info in TU.test(ws, ws / "ref", T.S_NROW, T.S_NCOL, T.S_NLAY, pts):
        check(f"disu: {name}", ok, info)
    ug, sg, uh, sh_ = ws / "gwf.disu.grb", ws / "ref" / "gwf.dis.grb", ws / "gwf.hds", ws / "ref" / "gwf.hds"
    ncpl = T.S_NROW * T.S_NCOL
    nodelay = [ncpl] * T.S_NLAY
    x, y, k = 625.0, 375.0, 2
    r_, c_ = R.cellid(sg, x, y, layer=k)[1:]
    node = k * ncpl + r_ * T.S_NCOL + c_
    zk = 0.5 * (T.S_BOTM[1] + T.S_BOTM[2])
    # regression (a): the old cellid returned (2, node2d) here, which flopy writes as node 3 (disu P10/P11)
    raises("disu: cellid(grb, x, y, layer=2) on DISU raises ValueError (was a silent 2-tuple)",
           lambda: R.cellid(ug, x, y, layer=k), ValueError, "DISU has no layer index")
    check("disu: cellid(layer=2, nodelay=) = (node,) of the DIS twin", R.cellid(ug, x, y, layer=k, nodelay=nodelay)
          == (node,), f"{R.cellid(ug, x, y, layer=k, nodelay=nodelay)} vs ({node},)")
    check("disu: cellid(z=) = (node,)", R.cellid(ug, x, y, z=zk) == (node,), f"{R.cellid(ug, x, y, z=zk)}")
    check("disu: icell(z=) = node + 1 = DIS icell", R.icell(ug, x, y, z=zk) == node + 1 == R.icell(sg, x, y, layer=k))
    check("disu: cellid without z/layer = top-most node (layer 0)", R.cellid(ug, x, y) == (r_ * T.S_NCOL + c_,),
          f"{R.cellid(ug, x, y)}")
    raises("disu: value_at without z/nodes on a multi-layer DISU -> ValueError", lambda: R.value_at(uh, ug, x, y),
           ValueError, "several layers")
    raises("disu: icell(layer=1) without nodelay -> ValueError", lambda: R.icell(ug, x, y, layer=1), ValueError, "layer")
    rng = np.random.default_rng(3)
    for xx, yy in rng.uniform(40, 1000, (4, 2)):
        for kk in range(T.S_NLAY):
            zz = 0.5 * (([T.S_TOP] + T.S_BOTM)[kk] + T.S_BOTM[kk])
            hd = R.value_at(sh_, sg, xx, yy, layer=kk)
            close(f"disu: value_at(z={zz:g}) = value_at(layer={kk}, nodelay) at ({xx:.0f}, {yy:.0f})",
                  R.value_at(uh, ug, xx, yy, z=zz), R.value_at(uh, ug, xx, yy, layer=kk, nodelay=nodelay), rtol=1e-12)
            if kk == 2 and abs(xx - round((xx - 25) / 50) * 50 - 25) < 1e-9:
                close("disu: DISU = DIS twin at a node centre", R.value_at(uh, ug, xx, yy, z=zz), hd, rtol=1e-9)
    t, v = R.series_at(uh, ug, x, y, z=zk)
    close("disu: series_at(z=) = value_at", v, [R.value_at(uh, ug, x, y, z=zk)])
    close("disu: drawdown_at(t0 = t1) = 0", R.drawdown_at(uh, ug, x, y, (0, 0), (0, 0), z=zk), 0.0)
    close("disu: value_at at a node centre = DIS twin", R.value_at(uh, ug, x, y, layer=k, nodelay=nodelay),
          R.value_at(sh_, sg, x, y, layer=k), rtol=1e-9)
    hz = R.value_at(wp / "gwf.hds", wp / "gwf.disu.grb", 525.0, 375.0, z=10.0)
    hdis = flopy.utils.HeadFile(str(wp / "ref" / "gwf.hds")).get_data()[2, 7, 10]
    close("disu: z-slice in the pinch-out window = DIS layer 3", hz, hdis, rtol=1e-9)
    close("disu: budget_term WEL on the DISU cbc", R.budget_term(ws / "gwf.cbc", "WEL"), T.S_Q)


def test_lst_no_time_units():
    """Regression (b): budget_term(<.lst>) with TDIS time_units unset printed 'TIME STEP LENGTH = v' and the
    parser raised "could not convert string to float: '='"."""
    out = {}
    for tu in (None, "days"):
        ws = BASE / f"lst_units_{tu}"
        sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=EXE)
        flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(10.0, 4, 1.0), (5.0, 2, 1.0)], time_units=tu)
        flopy.mf6.ModflowIms(sim)
        g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
        flopy.mf6.ModflowGwfdis(g, nrow=1, ncol=10, delr=10.0, delc=10.0, top=10.0, botm=0.0)
        flopy.mf6.ModflowGwfic(g, strt=5.0)
        flopy.mf6.ModflowGwfnpf(g, k=1.0)
        flopy.mf6.ModflowGwfsto(g, ss=1e-4, transient={0: True})
        flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 5.0]])
        flopy.mf6.ModflowGwfwel(g, stress_period_data={0: [[(0, 0, 9), -1.0]], 1: [[(0, 0, 9), -2.0]]})
        flopy.mf6.ModflowGwfoc(g, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")],
                               printrecord=[("BUDGET", "ALL")])
        run(sim)
        txt = (ws / "gwf.lst").read_text()
        check(f"lst time_units={tu}: .lst format " + ("'TIME STEP LENGTH = v'" if tu is None else "unit columns"),
              ("TIME STEP LENGTH =" in txt) == (tu is None))
        out[tu] = [R.budget_term(ws / "gwf.lst", "WEL"), R.budget_term(ws / "gwf.lst", "WEL", 0, 15.0),
                   R.budget_term(ws / "gwf.lst", "WEL", 2.5, 12.5), R.budget_term(ws / "gwf.lst", "WEL", 5.0)]
        close(f"lst time_units={tu}: budget_term(lst) rate, volumes [0, 15] and [2.5, 12.5], rate at t=5",
              out[tu], [-2.0, -20.0, -12.5, -1.0], rtol=1e-4)     # 7.5 d x -1 + 2.5 d x -2
        close(f"lst time_units={tu}: .lst volume = .cbc volume", out[tu][1],
              R.budget_term(ws / "gwf.cbc", "WEL", 0, 15.0), rtol=1e-4)


def test_bitwise():
    """DIS and DISV results are BITWISE identical to the mf6_read of the last commit (git HEAD), so the merge
    changed nothing for existing callers. Skipped (with a note) when git or the HEAD version is not available."""
    import subprocess
    import tempfile as tf
    try:
        src = subprocess.run(["git", "-C", str(HERE), "show", "HEAD:./mf6_read.py"], capture_output=True,
                             text=True, check=True).stdout
    except Exception as e:  # noqa: BLE001
        check("bitwise: git HEAD version of mf6_read.py available (skipped)", True, repr(e)[:80])
        return
    with tf.TemporaryDirectory() as d:
        f = Path(d) / "mf6_read_head.py"
        f.write_text(src)
        O = _load_file(f, "_mf6_read_head")
    T = tmpl("gwf-builder/reference/gwf_template.py")
    wells, theis = BASE / "bit_gwf_well", BASE / "bit_gwf_theis"
    sim = run(T.build(wells, EXE, "well"))
    run(T.build(theis, EXE, "theis"))
    Td = tmpl("disv-builder/reference/disv_template.py")
    wv = BASE / "bit_disv"
    wv.mkdir(parents=True, exist_ok=True)
    run(Td.build_refined(wv, EXE, True, "gridgen"))
    mg = sim.get_model(T.GWF).modelgrid
    rng = np.random.default_rng(7)
    x0, x1, y0, y1 = mg.extent
    pts = [(float(a), float(b)) for a, b in rng.uniform([x0, y0], [x1, y1], (25, 2))]
    pts += [(float(mg.xcellcenters[3, 4]), float(mg.ycellcenters[3, 4])), (x0 + 1e-3, y1 - 1e-3)]
    n, bad = 0, []

    def same(label, fn):
        """fn(module) evaluated with the new and the HEAD module: equal values, or the same exception type."""
        nonlocal n
        n += 1
        out = []
        for mod in (R, O):
            try:
                out.append(("ok", np.asarray(fn(mod))))
            except Exception as e:  # noqa: BLE001
                out.append(("exc", type(e).__name__))
        (ka, a), (kb, b) = out
        if ka == kb == "ok":
            good = a.shape == b.shape and np.array_equal(a, b, equal_nan=a.dtype.kind == "f")
        else:
            good = ka == kb and a == b
        if not good:
            bad.append(f"{label}: {a if ka == 'exc' else a.ravel()[:3]} vs {b if kb == 'exc' else b.ravel()[:3]}")
    for ws, grbn in ((wells, "gwf.dis.grb"), (theis, "gwf.dis.grb"), (wv, f"{Td.GWF}.disv.grb")):
        grb = ws / grbn
        hds = next(ws.glob("*.hds"))
        cbf = next(ws.glob("*.cbc"))
        lst = next(p for p in ws.glob("*.lst") if p.name != "mfsim.lst")
        g = flopy.mf6.utils.MfGrdFile(str(grb)).modelgrid
        e = g.extent
        zmid = float(np.mean(g.top)) - 0.5 * float(np.mean(g.top) - np.mean(np.asarray(g.botm)[0]))
        for x, y in pts:
            x = e[0] + (x - x0) / (x1 - x0) * (e[1] - e[0])
            y = e[2] + (y - y0) / (y1 - y0) * (e[3] - e[2])
            same("value_at", lambda M: M.value_at(hds, grb, x, y))
            same("value_at time layer=0", lambda M: M.value_at(hds, grb, x, y, time=0.3, layer=0))
            same("series_at", lambda M: M.series_at(hds, grb, x, y)[1])
            same("icell", lambda M: M.icell(grb, x, y))
            same("cellid", lambda M: M.cellid(grb, x, y))
            same("cellid z", lambda M: M.cellid(grb, x, y, z=zmid))
            same("drawdown_at", lambda M: M.drawdown_at(hds, grb, x, y, (0, 0), (0, 0)))
        for term in ("WEL", "CHD"):
            same(f"budget_term cbc {term}", lambda M: M.budget_term(cbf, term))
            same(f"budget_term lst {term}", lambda M: M.budget_term(lst, term))
        tt = np.array(flopy.utils.HeadFile(str(hds)).get_times())
        if len(tt) > 1:
            same("budget_term cbc volume", lambda M: M.budget_term(cbf, "WEL", 0, tt[-1]))
            same("budget_term lst volume", lambda M: M.budget_term(lst, "WEL", 0, tt[-1]))
    check(f"bitwise: DIS/DISV results identical to git HEAD mf6_read ({n} comparisons, 3 workspaces)", not bad,
          "; ".join(bad[:3]))


def test_exchange():
    """sim_layout / value_at_sim / model_at / exchange_flows (from exchange-builder/tools_exchange.py, which
    re-exports them) vs the single-model twin (ref/) and the .lst; DIS value_at next to an LGR child leaves out the
    inactive parent cells (1e30) instead of mixing them in (was 1e29-6e29)."""
    sys.path.insert(0, str(ROOT / "exchange-builder"))
    import tools_exchange as TX
    check("exchange: tools_exchange re-exports mf6_read", TX.value_at_sim is R.value_at_sim and
          TX.exchange_flows is R.exchange_flows and TX.sim_layout is R.sim_layout and TX.Model is R.SimModel)
    tpl = ROOT / "exchange-builder" / "reference" / "exchange_template.py"
    lg = _cli(tpl, BASE / "ex_lgr_gnc", "--mode", "lgr", "--exchange", "gnc")
    tr = _cli(tpl, BASE / "ex_transport", "--mode", "transport")
    T = _load_file(tpl, "_t_exchange")
    lay = R.sim_layout(lg)
    check("exchange: sim_layout finds 2 GWF models and 1 GWF-GWF exchange",
          sorted(lay["models"]) == ["GWF_C", "GWF_P"] and [e.etype for e in lay["exchanges"]] == ["GWF6-GWF6"])
    for x, y in ((1050.0, 1050.0), (690.0, 1050.0), (650.0, 1050.0), (1500.0, 300.0)):
        v, r = R.value_at_sim(lg, x, y), R.value_at_sim(lg / "ref", x, y)
        check(f"exchange: value_at_sim({x:g}, {y:g}) vs fine twin within 0.01 m", abs(v - r) < 0.01, f"{v:.5f} vs {r:.5f}")
    check("exchange: model_at(1050, 1050) = child cell", R.model_at(lg, 1050.0, 1050.0) == ("gwf_c", (0, 17, 17)),
          str(R.model_at(lg, 1050.0, 1050.0)))
    f = R.exchange_flows(lg)
    close("exchange: exchange_flows total = |Q_WELL| (all pumped water crosses the interface)", f["total"],
          -T.Q_WELL, rtol=1e-9, atol=1e-6)
    ft = R.exchange_flows(tr, exchange="split.gwtgwt", time=1500.0)
    lst = R.budget_term(tr / "gwt_e.lst", "FLOW-JA-FACE", t0=1500.0, package="GWT-GWT_4")
    close("exchange: exchange_flows(GWT, t=1500) = gwt_e .lst FLOW-JA-FACE GWT-GWT_4", ft["total"], lst, rtol=1e-3)
    c, cr = (R.value_at_sim(w, 760.0, 500.0, text="CONCENTRATION", time=1500.0) for w in (tr, tr / "ref"))
    close("exchange: value_at_sim CONCENTRATION across the split = one model", c, cr, rtol=1e-9, atol=1e-9)
    # DIS masking of inactive / dry neighbours (exchange-builder P8)
    hp = flopy.utils.HeadFile(str(lg / "gwf_p.hds")).get_data()
    p = R.value_at(lg / "gwf_p.hds", lg / "gwf_p.dis.grb", 660.0, 1050.0)
    mg = flopy.mf6.utils.MfGrdFile(str(lg / "gwf_p.dis.grb")).modelgrid
    r_, c_ = mg.intersect(660.0, 1050.0)
    wet = hp[0][max(r_ - 1, 0):r_ + 2, max(c_ - 1, 0):c_ + 2]
    wet = wet[np.abs(wet) < 1e29]
    check("exchange: DIS value_at(parent) next to the child: a head within the wet neighbours (not the 1e30 mix)",
          p < 1e28 and wet.min() - 1e-9 <= p <= wet.max() + 1e-9, f"{p:.5f} in [{wet.min():.5f}, {wet.max():.5f}]")
    check("exchange: DIS value_at(parent) inside an inactive parent cell returns the marker (>= 1e29)",
          R.value_at(lg / "gwf_p.hds", lg / "gwf_p.dis.grb", 1050.0, 1050.0) >= 1e29)


def test_timeseries():
    """read_ts / step_value / series_integral / tdis_info / ats_log / step_bounds / saved_times (from
    timeseries-builder/tools_timeseries.py, which re-exports them) vs the WEL budget of every step and the
    ATS steps in mfsim.lst."""
    sys.path.insert(0, str(ROOT / "timeseries-builder"))
    import tools_timeseries as TS
    check("timeseries: tools_timeseries re-exports mf6_read", TS.read_ts is R.read_ts and TS.step_value is R.step_value
          and TS.value_at is R.ts_value_at and TS.Series is R.TsSeries)
    tpl = ROOT / "timeseries-builder" / "reference" / "timeseries_template.py"
    for method in ("STEPWISE", "LINEAR"):
        ws = _cli(tpl, BASE / f"ts_wel_{method}", "--mode", "wel", "--method", method)
        s = next(iter(R.read_ts(ws / "wel.ts").values()))
        check(f"timeseries {method}: read_ts method", s.method == method, s.method)
        b = R.step_bounds(ws / "gwf.cbc")
        cb = cbc(ws / "gwf.cbc")
        ncol = flopy.mf6.utils.MfGrdFile(str(ws / "gwf.dis.grb")).modelgrid.ncol
        node = 5 * ncol + 8 + 1                               # the TS-linked well (0, 5, 8)
        got = [R.step_value(s, t0, t1) for _, _, t0, t1 in b]
        raw = []
        for kper, kstp, _, _ in b:
            d = cb.get_data(text="WEL", kstpkper=(kstp - 1, kper - 1))[0]
            raw.append(float(d["q"][d["node"] == node].sum()))
        close(f"timeseries {method}: step_value = WEL budget of the TS row, every step ({len(b)} steps)", got, raw,
              rtol=1e-6, atol=1e-6)
        tend = R.tdis_info(ws)["tend"]
        close(f"timeseries {method}: series_integral(0, t_end) = budget_term volume of the TS row",
              R.series_integral(s, 0.0, tend), R.budget_term(ws / "gwf.cbc", "WEL", 0.0, tend, node=node), rtol=1e-6)
        close(f"timeseries {method}: saved_times = budget step ends", R.saved_times(ws / "gwf.hds"), [x[3] for x in b])
    ws = _cli(tpl, BASE / "ts_ats", "--mode", "ats")
    info, log = R.tdis_info(ws), R.ats_log(ws / "mfsim.lst")
    nsave = len(R.step_bounds(next(p for p in ws.glob("*.cbc"))))
    check("timeseries ats: tdis_info finds the ATS file and rows", info["ats_file"] is not None and bool(info["ats"]),
          str(info["ats_file"]))
    check("timeseries ats: ats_log steps = saved budget steps", sum(log["steps"].values()) == nsave,
          f"{log['steps']} vs {nsave}")


def test_reactive():
    """sorbate / decay_series / isotherm (from reactive-builder/tools_reactive.py, which re-exports them):
    sorbate file = isotherm(C); decay_series integral = -(DECAY-AQUEOUS + DECAY-SORBED) of the .lst."""
    sys.path.insert(0, str(ROOT / "reactive-builder"))
    import tools_reactive as TR
    check("reactive: tools_reactive re-exports mf6_read", TR.sorbate is R.sorbate and TR.decay_series is R.decay_series
          and TR.isotherm is R.isotherm)
    tpl = ROOT / "reactive-builder" / "reference" / "reactive_template.py"
    T = _load_file(tpl, "_t_reactive")
    ws = _cli(tpl, BASE / "re_linear", "--mode", "linear")
    c = flopy.utils.HeadFile(str(ws / "trans.ucn"), text="CONCENTRATION").get_alldata()[-1]
    close("reactive: sorbate = isotherm(C) (linear Kd)", R.sorbate(ws), R.isotherm(c, "linear", T.KD), rtol=1e-6,
          atol=1e-12)
    t, s_all = R.sorbate(ws, time="all")
    check("reactive: sorbate(time='all') one array per saved time", len(t) == len(s_all) and len(t) > 1, str(len(t)))
    ws = _cli(tpl, BASE / "re_decay_both", "--mode", "decay_both")
    tt, dt, dec = R.decay_series(ws)
    lst = ws / f"{R._ist_props(ws)['gwt']}.lst"
    want = -(R.budget_term(lst, "DECAY-AQUEOUS", 0, tt[-1]) + R.budget_term(lst, "DECAY-SORBED", 0, tt[-1]))
    close("reactive: decay_series integral = -(DECAY-AQUEOUS + DECAY-SORBED) volume of the .lst",
          float(np.sum(dec * dt)), want, rtol=1e-4)


def test_props():
    """props_in_effect / grid_cells / obs_vs_output (from props-builder/tools_props.py, which re-exports them);
    budget_term(..., "RCH"/"EVT") also finds RCHA / EVTA."""
    sys.path.insert(0, str(ROOT / "props-builder"))
    import tools_props as TP
    check("props: tools_props re-exports mf6_read", TP.props_in_effect is R.props_in_effect and
          TP.obs_vs_output is R.obs_vs_output and TP.grid_cells is R.grid_cells and TP.blocks is R.pp_blocks)
    tpl = ROOT / "props-builder" / "reference" / "props_template.py"
    ws = _cli(tpl, BASE / "pp_obs", "--mode", "obs", "--no-twins")
    rows = R.obs_vs_output(ws)
    worst = max((r["max_err"] / max(r["scale"], 1e-30) for r in rows if r["n"]), default=float("inf"))
    check("props: obs_vs_output, every observation = binary output (rel 1e-6)", rows and worst <= 1e-6,
          f"{len(rows)} obs, worst rel {worst:.2g}")
    ws = _cli(tpl, BASE / "pp_tvk", "--mode", "tvk", "--no-twins")
    k0, k1 = R.props_in_effect(ws, 0)["k"], R.props_in_effect(ws, 1)["k"]
    check("props: props_in_effect, TVK changes K in period 2", k0.shape == k1.shape and not np.array_equal(k0, k1),
          f"{np.unique(k0)} -> {np.unique(k1)}")
    ws = _cli(tpl, BASE / "pp_grid", "--mode", "grid", "--no-twins")
    gc = R.grid_cells(ws, "CHD-1", 0)
    nb = len(cbc(ws / "gwf.cbc").get_data(text="CHD")[0])
    check("props: grid_cells(CHD) = CHD budget entries", len(gc["cells"]) == nb, f"{len(gc['cells'])} vs {nb}")
    ws = _cli(tpl, BASE / "pp_arrays", "--mode", "arrays", "--no-twins")
    for term, arr in (("RCH", "RCHA"), ("EVT", "EVTA")):
        for f in (ws / "gwf.cbc", ws / "gwf.lst"):
            try:
                close(f"props: budget_term({f.suffix}, '{term}') = '{arr}' (alias)", R.budget_term(f, term),
                      R.budget_term(f, arr))
            except KeyError as e:
                check(f"props: budget_term({f.suffix}, '{term}') = '{arr}' (alias)", False, str(e)[:100])


def test_run():
    """skills_v2/tools/mf6_run.py (run_mf6, fresh_files, Runner/RunFailed, IterLog, run_parallel, bisect_limit,
    check_active), re-exported by iterate-builder/tools_iterate.py: its self-test on MF6, plus a stale-file
    run, two Runner clones in parallel and an IterLog round trip."""
    import json
    import mf6_run as MR
    sys.path.insert(0, str(ROOT / "iterate-builder"))
    import tools_iterate as TI
    check("run: tools_iterate re-exports mf6_run", TI.run_mf6 is MR.run_mf6 and TI.Runner is MR.Runner and
          TI.bisect_limit is MR.bisect_limit and TI.RunFailed is MR.RunFailed and TI.IterLog is MR.IterLog)
    _collect("run (tools_iterate --test)", TI._test, EXE)
    ws = BASE / "run_k"
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=EXE)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(g, nrow=1, ncol=11, delr=10.0, delc=1.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfic(g, strt=5.0)
    flopy.mf6.ModflowGwfnpf(g, k=10.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 5.0], [(0, 0, 10), 5.0]])
    flopy.mf6.ModflowGwfrcha(g, recharge=1e-3)
    flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    r = MR.run_mf6(ws, EXE, outputs=["gwf.hds"])
    check("run: run_mf6 ok, normal, fresh", r.ok and r.normal and r.fresh, r.tail[-80:])
    stale = MR.fresh_files(ws, ["gwf.hds", "nosuch.cbc"], r.t_start + 3600.0)
    check("run: fresh_files lists files older than t_start and missing files", stale == ["gwf.hds", "nosuch.cbc"],
          str(stale))
    log = MR.IterLog(ws / "iterate_log.json", kind="bisection", mode="test")

    def apply(s, p):
        m = s.get_model("gwf")
        m.npf.k.set_data(p["k"])
        return [m.npf]

    def read(w):
        return {"hmax": float(flopy.utils.HeadFile(str(Path(w) / "gwf.hds")).get_data().max())}

    base = MR.Runner(sim, apply, read, EXE, outputs=["gwf.hds"], log=log)
    pars = [{"k": k} for k in (5.0, 10.0, 20.0, 40.0)]
    par = MR.run_parallel([base.clone(BASE / "run_k1"), base.clone(BASE / "run_k2")], pars)
    ser = [base.run(p) for p in pars]
    close("run: run_parallel (2 cloned workspaces) = serial runs, in input order", [d["hmax"] for d in par],
          [d["hmax"] for d in ser])
    lim = 0.01                                             # mound 0.125 / K m: K >= 12.5 m/d
    res = MR.bisect_limit(lambda k: base.run({"k": k})["hmax"] - 5.0, 40.0, 1.0, lim, 0.01, sense="<=")
    ok, txt = MR.check_active(res["g_x"], res["g_beyond"], lim, 1e-4)
    check(f"run: bisect_limit min K for a mound <= {lim} m: feasible end (K = 12.5), active, violated beyond",
          res["g_x"] <= lim < res["g_beyond"] and ok and abs(res["x"] - 12.5) <= 0.01, f"K = {res['x']:.4f}, {txt}")
    log.set(x=res["x"])
    d = json.loads(log.save().read_text())
    check("run: IterLog round trip (runs, result)", len(d["runs"]) == base.nruns and d["result"]["x"] == res["x"],
          f"{len(d['runs'])} runs")


def test_reader_fixes():
    """2026-09-30 reader fixes: budget_term on a .lst value printed with a 3-digit exponent and no E
    (6.4601-100, MF6 Fortran format), and uzf_recharge with rejected infiltration moved by MVR
    (REJ-INF-TO-MVR is part of 'rejected'; separate key rejected_to_mvr)."""
    close("fixes: _num('6.4601-100') = 6.4601e-100 (MF6 3-digit exponent without E)",
          [R._num("6.4601-100"), R._num("-1.5+101"), R._num("2.5E-03")], [6.4601e-100, -1.5e101, 2.5e-3], rtol=0)
    ws = BASE / "lst_units_days"
    if not (ws / "gwf.lst").exists():
        test_lst_no_time_units()
    import re
    src = (ws / "gwf.lst").read_text().splitlines(keepends=True)
    out, done = [], 0
    row = re.compile(r"^(\s*WEL\s*=\s*\S+\s+WEL\s*=\s*)(\S+)(.*)$", re.S)
    for line in src:                       # the first nonzero WEL rate (OUT column, step 1) -> 1.0000-100
        m = row.match(line)
        if done < 1 and m and float(m.group(2)) != 0.0:
            line = m.group(1) + "1.0000-100".rjust(len(m.group(2))) + m.group(3)
            done += 1
        out.append(line)
    fws = BASE / "lst_fortran_exp"
    shutil.rmtree(fws, ignore_errors=True)
    shutil.copytree(ws, fws)
    (fws / "gwf.lst").write_text("".join(out))
    t, d, v = R._lst_series(fws / "gwf.lst", "WEL", part="out")
    check("fixes: budget_term(.lst) reads a '1.0000-100' rate as 1e-100, not nan", done == 1 and v[0] == 1e-100
          and not np.isnan(R.budget_term(fws / "gwf.lst", "WEL", t0=float(t[0]))), f"first step out-rate {v[0]!r}")
    tpl = ROOT / "mvr-builder" / "reference" / "mvr_template.py"
    ws = _cli(tpl, BASE / "mvr_uzf", "--mode", "uzf")
    u = R.uzf_recharge(ws, t0=0.0, t1=float(cbc(ws / "gwf.uzf.bud").get_times()[-1]))
    ub = cbc(ws / "gwf.uzf.bud")
    tt = np.array(ub.get_times())
    dts = np.diff(np.r_[0.0, tt])
    vol = lambda text: float(sum(-ub.get_data(text=text, totim=t)[0]["q"].sum() * dt for t, dt in zip(tt, dts)))  # noqa
    close("fixes: uzf_recharge rejected_to_mvr = -REJ-INF-TO-MVR volume", u["rejected_to_mvr"], vol("REJ-INF-TO-MVR"),
          rtol=1e-9, atol=1e-9)
    close("fixes: uzf_recharge rejected = -(REJ-INF + REJ-INF-TO-MVR)", u["rejected"],
          vol("REJ-INF") + vol("REJ-INF-TO-MVR"), rtol=1e-9, atol=1e-9)
    check("fixes: MVR moves rejected infiltration in mvr/uzf (the case the fix is about)", u["rejected_to_mvr"] > 0,
          f"{u['rejected_to_mvr']:.6g} m3")
    close("fixes: uzf_recharge actual_infiltration = infiltration - rejected", u["actual_infiltration"],
          u["infiltration"] - u["rejected"])


def test_lst_period_1000():
    """Regression (v2.6.2, Haiku MTR02 of the v2.6.1 pilot rerun): from stress period 1000 on MF6 prints
    'MASS BUDGET FOR ENTIRE MODEL AT END OF TIME STEP    1, STRESS PERIOD1000' (no space, I4 field). The GWT
    budget-table parser stopped at period 999, so check_reactive.py compared the mass at the end with the inflow
    up to period 999 and failed the total mass balance of a right model (+40 %). 999 short periods (0.01 d) and
    3 long ones (100 d), one step each: nearly all the mass enters after period 999, so the old parser fails the
    balance by ~97 % (it passed nothing past period 999)."""
    ws = BASE / "lst_period_1000"
    perioddata = [(0.01, 1, 1.0)] * 999 + [(100.0, 1, 1.0)] * 3
    nper, ttot = len(perioddata), sum(p[0] for p in perioddata)
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=EXE)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=perioddata, time_units="days")
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_f = flopy.mf6.ModflowIms(sim, pname="ims_f", complexity="SIMPLE", filename="gwf.ims")
    sim.register_ims_package(ims_f, ["gwf"])
    flopy.mf6.ModflowGwfdis(g, nrow=1, ncol=10, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfic(g, strt=1.0)
    flopy.mf6.ModflowGwfnpf(g, k=10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 9), 1.0]])
    flopy.mf6.ModflowGwfwel(g, stress_period_data=[[(0, 0, 0), 0.01, 1.0]], auxiliary=["CONCENTRATION"],
                            pname="WEL-1")
    flopy.mf6.ModflowGwfoc(g, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")])
    t = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    ims_t = flopy.mf6.ModflowIms(sim, pname="ims_t", complexity="SIMPLE", linear_acceleration="BICGSTAB",
                                 filename="gwt.ims")
    sim.register_ims_package(ims_t, ["gwt"])
    flopy.mf6.ModflowGwtdis(t, nrow=1, ncol=10, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwtic(t, strt=0.0)
    flopy.mf6.ModflowGwtadv(t, scheme="UPSTREAM")
    flopy.mf6.ModflowGwtmst(t, porosity=0.3, sorption="linear", bulk_density=1600.0, distcoef=1e-4)
    flopy.mf6.ModflowGwtssm(t, sources=[("WEL-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(t, budget_filerecord="gwt.cbc", concentration_filerecord="gwt.ucn",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")],
                           printrecord=[("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run(sim)
    txt = (ws / "gwt.lst").read_text()
    check("lst period 1000: MF6 prints 'STRESS PERIOD1000' (no space; the case of the regression)",
          "STRESS PERIOD1000" in txt)
    tabs = R._lst_mass_tables(ws / "gwt.lst").get("ENTIRE MODEL", [])
    check(f"lst period 1000: _lst_mass_tables reads all {nper} GWT budget tables, the last one of period {nper}",
          len(tabs) == nper and tabs[-1][1] == nper, f"{len(tabs)} tables, last period {tabs[-1][1] if tabs else None}")
    ssm_in = sum(r[3] for r in tabs[-1][2] if r[0] == "WEL" and r[2] == "IN")
    close(f"lst period 1000: cumulative SSM inflow of the last table = 0.01 m3/d x 1 g/m3 x {ttot:g} d",
          ssm_in, 0.01 * ttot, rtol=1e-4)
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1")
    import subprocess
    r = subprocess.run([sys.executable, str(ROOT / "reactive-builder" / "scripts" / "check_reactive.py"), str(ws)],
                       capture_output=True, text=True, env=env)
    line = next((l for l in r.stdout.splitlines() if "total mass balance" in l), "")
    check(f"lst period 1000: check_reactive.py total mass balance PASS over all {nper} periods", line.startswith("[PASS]"),
          line[:150] or r.stdout[-300:] + r.stderr[-300:])


def test_chf_olf():
    """CHF / OLF readers (EXPERIMENTAL): templates run on the develop MF6 ($MF6_DEVELOP); skipped without it.
    Stage readers vs flopy HeadFile(text="STAGE"), depth vs the analytical normal depth, OLF outflow = rain x area,
    OLF exchange into OLF = - into the aquifer."""
    dev = Path(os.environ.get("MF6_DEVELOP", str(Path("/opt/agentflopy/envs/mf6-develop/mf6"))))
    if not dev.exists():
        print(f"   SKIP: no develop MF6 at {dev} (scripts/get_mf6_develop.sh)")
        return
    C = _load_file(ROOT / "chf-builder" / "reference" / "chf_template.py", "_t_chf")
    ws = BASE / "chf_uniform"
    shutil.rmtree(ws, ignore_errors=True)
    e = C.build(ws, str(dev), "uniform")
    st, msg = C.run(ws, str(dev))
    check("chf: uniform template runs on the develop MF6", st == "normal", msg[:120])
    stg = flopy.utils.HeadFile(str(next(ws.glob("*.stg"))), text="STAGE", precision="double")
    close("chf_stage(all cells) = HeadFile(STAGE) last record", R.chf_stage(ws), stg.get_data().ravel(), rtol=0, atol=0)
    close("chf_depth(cell 25) = Manning normal depth", R.chf_depth(ws, cell=25), e["depth_normal"], rtol=1e-6)
    close("chf_face_flow(10 -> 11) = FLW inflow (steady, + = downstream)", R.chf_face_flow(ws, 10, 11), e["q"], rtol=1e-6)
    b = R.chf_budget(ws)
    close("chf_budget: ZDG out = FLW in", b["ZDG"][1], b["FLW"][0], rtol=1e-6)
    ws = BASE / "chf_coupled"
    shutil.rmtree(ws, ignore_errors=True)
    C.build(ws, str(dev), "coupled")
    C.run(ws, str(dev))
    qa, qc = R.chf_exchange(ws, into="aquifer"), R.chf_exchange(ws, into="channel")
    check("chf_exchange: into aquifer = - into channel, nonzero", qa is not None and qa != 0 and abs(qa + qc) <= 1e-9 * abs(qa),
          f"{qa} vs {qc}")
    O = _load_file(ROOT / "olf-builder" / "reference" / "olf_template.py", "_t_olf")
    ws = BASE / "olf_plane"
    shutil.rmtree(ws, ignore_errors=True)
    O.build(ws, "plane")
    rc = O.run(ws, str(dev), verbose=False)
    check("olf: plane template runs on the develop MF6", rc == 0, f"rc {rc}")
    stg = flopy.utils.HeadFile(str(next(ws.glob("*.stg"))), text="STAGE", precision="double")
    close("olf_stage = HeadFile(STAGE) last record", R.olf_stage(ws), stg.get_data().ravel(), rtol=0, atol=0)
    close("olf_outflow (ZDG, equilibrium) = rain x area = 1.2 m/d x 100 m2", R.olf_outflow(ws), 120.0, rtol=1e-4)
    check("olf_depth >= -1e-6 everywhere (no negative storage on the template)", float(np.min(R.olf_depth(ws))) >= -1e-6,
          f"min {float(np.min(R.olf_depth(ws))):.3g}")
    ws = BASE / "olf_coupled"
    shutil.rmtree(ws, ignore_errors=True)
    O.build(ws, "coupled")
    O.run(ws, str(dev), verbose=False)
    qo, qa = R.olf_exchange(ws, into="olf"), R.olf_exchange(ws, into="aquifer")
    check("olf_exchange: into olf = - into aquifer", qo is not None and abs(qo + qa) <= 1e-9 * max(abs(qo), 1e-12),
          f"{qo} vs {qa}")
    v = R.olf_volumes(ws)
    check("olf_volumes: has PCP and the exchange term", "PCP" in v and any(k.startswith("OLF-GWF") for k in v), str(sorted(v)))


TESTS = {"gwf": test_gwf, "gwt": test_gwt, "gwe": test_gwe, "prt": test_prt, "maw": test_maw, "sfr": test_sfr,
         "lak": test_lak, "uzf": test_uzf, "disv": test_disv, "gwe_adv": test_gwe_adv, "mvr": test_mvr,
         "hfb": test_hfb, "ist": test_ist, "csub": test_csub, "disu": test_disu, "lst_units": test_lst_no_time_units,
         "exchange": test_exchange, "timeseries": test_timeseries, "reactive": test_reactive, "props": test_props,
         "run": test_run, "reader_fixes": test_reader_fixes, "bitwise": test_bitwise, "chf_olf": test_chf_olf,
         "period_1000": test_lst_period_1000}


def main() -> int:
    global EXE, BASE
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True, help="path to mf6")
    ap.add_argument("--keep", type=Path, help="keep workspaces here (default: temp dir, deleted)")
    ap.add_argument("--only", default=",".join(TESTS))
    a = ap.parse_args()
    EXE = str(Path(a.exe).resolve())
    BASE = a.keep.resolve() if a.keep else Path(tempfile.mkdtemp(prefix="test_mf6_read_"))
    BASE.mkdir(parents=True, exist_ok=True)
    print(f"flopy {flopy.__version__}  numpy {np.__version__}  workspaces: {BASE}")
    errors = []
    for name in a.only.split(","):
        t0 = time.time()
        print(f"\n== {name}", flush=True)
        try:
            TESTS[name]()
        except Exception:
            tb = traceback.format_exc()
            errors.append((name, tb))
            check(f"{name}: ran without exception", False, tb.strip().splitlines()[-1])
            print(tb)
        print(f"   ({time.time() - t0:.1f} s)")
    nf = sum(not ok for _, ok, _ in RESULTS)
    print(f"\n{len(RESULTS)} checks, {nf} failed")
    for n, ok, d in RESULTS:
        if not ok:
            print(f"  FAIL {n}  {d}")
    if not a.keep:
        shutil.rmtree(BASE, ignore_errors=True)
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main())
