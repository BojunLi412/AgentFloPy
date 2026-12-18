"""Evidence: MST / IST keywords and defaults (audit rules mst-keywords, mst-decay-sorbed, mst-kd-units, ist-cim).

Column: 1 layer, 1 row, 60 x 2 m cells, q = 0.1 m/d (CHD 10 / 9.4 m, K = 10 m/d), n = 0.3, CHD inflow at C = 1
through SSM, alh 1 m, TVD, 3000 d in 300 steps. Reported: C at x = 59 m at 200 d (front: retardation) and at the
end (steady: decay).
  plain           no sorption, no decay
  kd_nosorption   DISTCOEF 0.001 m3/kg + BULK_DENSITY 1600 kg/m3 in GRIDDATA, no SORPTION option (R would be 6.33)
  kd_linear       the same with SORPTION LINEAR
  decay_nokeyword DECAY 0.005 1/d in GRIDDATA, no FIRST_ORDER_DECAY option
  decay           FIRST_ORDER_DECAY, DECAY 0.005
  sorb_decay_nods SORPTION LINEAR + FIRST_ORDER_DECAY, DECAY given, DECAY_SORBED omitted
  sorb_decay_ds0  ... DECAY_SORBED 0      (sorbed phase does not decay)
  sorb_decay_ds   ... DECAY_SORBED = DECAY
Closed box (IST): 1 cell, no flow, mobile IC 10, IST volfrac 0.2, porosity 0.3, zetaim 0.1 1/d, 50 d.
  ist_cim_unset   IST without CIM (MF6 default 0)
  ist_cim10       CIM 10
Reported: mobile C at the end, and the total mass (mobile + immobile) at the end vs the start.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

from _common import DEFAULT_EXE, DEFAULT_WORK, error_text, fresh, heads, rnd, run, save

NCOL, DX = 60, 2.0


def column(ws, exe, mst_kw):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(3000.0, 300, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=1, nrow=1, ncol=NCOL, delr=DX, delc=1.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    hr = 10.0 - 0.01 * DX * (NCOL - 1)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 10.0, 1.0], [(0, 0, NCOL - 1), hr, 0.0]],
                            auxiliary=["C"], pname="CHD-1")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    t = flopy.mf6.ModflowGwt(sim, modelname="t")
    ims2 = flopy.mf6.ModflowIms(sim, filename="t.ims", linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims2, ["t"])
    flopy.mf6.ModflowGwtdis(t, **dis)
    flopy.mf6.ModflowGwtic(t, strt=0.0)
    flopy.mf6.ModflowGwtadv(t, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(t, alh=1.0, ath1=0.1)
    flopy.mf6.ModflowGwtmst(t, porosity=0.3, **mst_kw)
    flopy.mf6.ModflowGwtssm(t, sources=[("CHD-1", "AUX", "C")])
    flopy.mf6.ModflowGwtoc(t, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="t")
    return sim


def ist_box(ws, exe, cim):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(50.0, 50, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=1, nrow=1, ncol=1, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    t = flopy.mf6.ModflowGwt(sim, modelname="t")
    ims2 = flopy.mf6.ModflowIms(sim, filename="t.ims", linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims2, ["t"])
    flopy.mf6.ModflowGwtdis(t, **dis)
    flopy.mf6.ModflowGwtic(t, strt=10.0)
    flopy.mf6.ModflowGwtmst(t, porosity=0.3)
    kw = {} if cim is None else {"cim": cim}
    flopy.mf6.ModflowGwtist(t, porosity=0.3, volfrac=0.2, zetaim=0.1, cim_filerecord="t.cim", **kw)
    flopy.mf6.ModflowGwtoc(t, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="t")
    return sim


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=DEFAULT_EXE)
    ap.add_argument("--work", type=Path, default=DEFAULT_WORK)
    a = ap.parse_args(argv)
    res = {}
    kd = dict(distcoef=0.001, bulk_density=1600.0)
    cases = {
        "plain": {},
        "kd_nosorption": dict(kd),
        "kd_linear": dict(kd, sorption="LINEAR"),
        "decay_nokeyword": dict(decay=0.005),
        "decay": dict(first_order_decay=True, decay=0.005),
        "sorb_decay_nods": dict(kd, sorption="LINEAR", first_order_decay=True, decay=0.005),
        "sorb_decay_ds0": dict(kd, sorption="LINEAR", first_order_decay=True, decay=0.005, decay_sorbed=0.0),
        "sorb_decay_ds": dict(kd, sorption="LINEAR", first_order_decay=True, decay=0.005, decay_sorbed=0.005),
    }
    for name, kw in cases.items():
        ws = fresh(a.work / "mst_ist" / name)
        ok, buff = run(column(ws, a.exe, kw), expect_ok=False)
        if not ok:
            res[name] = {"mf6": "ERROR", "message": error_text(ws, buff)}
        else:
            hf = heads(ws, "t", "CONCENTRATION")
            t200 = min(hf.get_times(), key=lambda x: abs(x - 200.0))
            res[name] = rnd({"c_x59_200d": float(hf.get_data(totim=t200)[0, 0, 29]),
                             "c_x59_end": float(hf.get_data()[0, 0, 29])})
        print(name, res[name])
    for name, cim in {"ist_cim_unset": None, "ist_cim10": 10.0}.items():
        ws = fresh(a.work / "mst_ist" / name)
        run(ist_box(ws, a.exe, cim))
        cm = float(heads(ws, "t", "CONCENTRATION").get_data()[0, 0, 0])
        ci = float(flopy.utils.HeadFile(str(ws / "t.cim"), text="CIM").get_data()[0, 0, 0])
        vol = 1000.0
        m0 = vol * 0.8 * 0.3 * 10.0 + vol * 0.2 * 0.3 * (cim or 0.0)
        m1 = vol * 0.8 * 0.3 * cm + vol * 0.2 * 0.3 * ci
        res[name] = rnd({"c_mobile_end": cm, "c_immobile_end": ci, "mass_start": m0, "mass_end": m1})
        print(name, res[name])
    save("mst_ist", res)
    return res


if __name__ == "__main__":
    main()
