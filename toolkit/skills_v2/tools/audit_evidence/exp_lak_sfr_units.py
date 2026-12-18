"""Evidence: LAK outlet and SFR Manning equations are evaluated in SECONDS and METERS unless TIME_CONVERSION /
LENGTH_CONVERSION say otherwise; MF6 does not read the TDIS / DIS unit labels for this (audit rule lak-sfr-units).

LAK: one lake (bottom 18 m) on the centre cell of a 3 x 3 x 100 m single-layer model (CHD 15 m on the ring, bedleak 1e-6 1/d so
     the aquifer exchange is negligible), inflow 2000 m3/d, one WEIR outlet (invert 18.3 m, width 4 m) leaving the
     model, 20 d transient to equilibrium (a steady run did not converge). Hand check: Q = (2/3)(0.61) sqrt(2 g) w h^1.5 with g in model units.
     The feet version uses the same geometry in feet (x 3.28081) and inflow in ft3/d.
SFR: 10 reaches of 100 m, width 10 m, slope 0.001, n = 0.03, rhk 1e-6 (isolated), inflow 1 m3/s = 86400 m3/d,
     steady. Hand check: wide-channel Manning depth d = (Q n / (c w S^0.5))^(3/5), c = 86400 (m, d) or
     1.486 * 86400 (ft, d).
Reported: lake stage and weir outflow, or the reach-5 depth, against the hand check.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

from _common import DEFAULT_EXE, DEFAULT_WORK, fresh, rnd, run, save

FT = 3.28081


def lak_model(ws, exe, units="meters", tc=None, lc=None):
    f = FT if units == "feet" else 1.0
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    # transient (lake storage) run to equilibrium: a steady weir lake with 2 cm over the crest did not converge
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(20.0, 200, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_maximum=2000, inner_maximum=300,
                         outer_dvclose=1e-6, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, length_units=units, nlay=1, nrow=3, ncol=3, delr=100 * f, delc=100 * f,
                            top=18 * f, botm=0.0)                    # lake bottom (VERTICAL: cell top) 18 m
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0 * f)
    flopy.mf6.ModflowGwfic(gwf, strt=15 * f)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5 / f, transient={0: True})
    ring = [(0, i, j) for i in range(3) for j in range(3) if (i, j) != (1, 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[c, 15 * f] for c in ring])
    kw = {}
    if tc is not None:
        kw["time_conversion"] = tc
    if lc is not None:
        kw["length_conversion"] = lc
    flopy.mf6.ModflowGwflak(
        gwf, nlakes=1, noutlets=1, packagedata=[[0, 18.33 * f, 1]], maximum_iterations=1000,
        connectiondata=[[0, 0, (0, 1, 1), "VERTICAL", 1e-6, 0.0, 0.0, 0.0, 0.0]],
        outlets=[[0, 0, -1, "WEIR", 18.3 * f, 4.0 * f, 0.0, 0.0]],
        perioddata={0: [[0, "INFLOW", 2000.0 * f ** 3]]}, stage_filerecord="lak.stg",
        budget_filerecord="lak.cbc", **kw)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim, f


def lak_result(ws, f):
    stage = float(flopy.utils.HeadFile(str(ws / "lak.stg"), text="STAGE").get_data().ravel()[0])
    cb = flopy.utils.CellBudgetFile(str(ws / "lak.cbc"))
    q = float(abs(cb.get_data(text="EXT-OUTFLOW")[-1]["q"].sum()))
    g = 9.81 * FT if f != 1.0 else 9.81                        # model length units per s2
    g *= 86400.0 ** 2
    h = max(stage - 18.3 * f, 0.0)
    qhand = (2.0 / 3.0) * 0.61 * np.sqrt(2 * g) * 4.0 * f * h ** 1.5
    return {"stage": stage, "depth_over_weir": h, "outflow": q, "inflow": 2000.0 * f ** 3, "weir_hand_at_stage": qhand}


def sfr_model(ws, exe, units="meters", tc=None, lc=None):
    f = FT if units == "feet" else 1.0
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_maximum=500, inner_maximum=300,
                         linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    n = 10
    flopy.mf6.ModflowGwfdis(gwf, length_units=units, nlay=1, nrow=1, ncol=n, delr=100 * f, delc=100 * f,
                            top=20 * f, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0 * f)
    flopy.mf6.ModflowGwfic(gwf, strt=10 * f)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 10 * f], [(0, 0, n - 1), 10 * f]])
    pk = [[i, (0, 0, i), 100 * f, 10 * f, 0.001, (17 - 0.1 * i) * f, 1.0 * f, 1e-6, 0.03,
           (1 if i in (0, n - 1) else 2), 1.0, 0] for i in range(n)]
    conn = [[i] + ([i - 1] if i > 0 else []) + ([-(i + 1)] if i < n - 1 else []) for i in range(n)]
    kw = {}
    if tc is not None:
        kw["time_conversion"] = tc
    if lc is not None:
        kw["length_conversion"] = lc
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=n, packagedata=pk, connectiondata=conn,
                            perioddata={0: [[0, "INFLOW", 86400.0 * f ** 3]]}, stage_filerecord="sfr.stg", **kw)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    return sim, f


def sfr_result(ws, f):
    stg = flopy.utils.HeadFile(str(ws / "sfr.stg"), text="STAGE").get_data().ravel()
    d = float(stg[4] - (17 - 0.4) * f)
    c = 86400.0 * (1.486 if f != 1.0 else 1.0)
    dhand = (86400.0 * f ** 3 * 0.03 / (c * 10 * f * np.sqrt(0.001))) ** 0.6
    return {"depth_reach5": d, "manning_hand": dhand}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=DEFAULT_EXE)
    ap.add_argument("--work", type=Path, default=DEFAULT_WORK)
    a = ap.parse_args(argv)
    res = {}
    cases = {"m_none": ("meters", None, None), "m_tc86400": ("meters", 86400.0, None),
             "ft_tc86400": ("feet", 86400.0, None), "ft_tc86400_lc": ("feet", 86400.0, FT)}
    for name, (u, tc, lc) in cases.items():
        ws = fresh(a.work / "lak_sfr_units" / f"lak_{name}")
        sim, f = lak_model(ws, a.exe, u, tc, lc)
        run(sim)
        res[f"lak_{name}"] = rnd(lak_result(ws, f))
        print("lak", name, res[f"lak_{name}"])
        ws = fresh(a.work / "lak_sfr_units" / f"sfr_{name}")
        sim, f = sfr_model(ws, a.exe, u, tc, lc)
        run(sim)
        res[f"sfr_{name}"] = rnd(sfr_result(ws, f))
        print("sfr", name, res[f"sfr_{name}"])
    save("lak_sfr_units", res)
    return res


if __name__ == "__main__":
    main()
