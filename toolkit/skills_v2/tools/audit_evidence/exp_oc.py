"""Evidence: OC writes only what its SAVE records name (audit rule oc-saves).

Model: 5 x 5 cells, CHD on two sides, one well, 3 transient periods of 10 d (5 steps each); GWT with CNC.
  head_last       GWF OC SAVE HEAD LAST, no budget file record    -> head times saved, no .cbc
  head_all_budget GWF OC SAVE HEAD ALL, SAVE BUDGET ALL           -> head times saved, .cbc size
  gwt_nosave      GWT OC with no CONCENTRATION save record          -> .ucn written?
Reported: the times in the head file, whether gwf.cbc / gwt.ucn exist (and their size).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import flopy

from _common import DEFAULT_EXE, DEFAULT_WORK, fresh, rnd, run, save


def build(ws, exe, gwf_save, budget, gwt_save):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=3, perioddata=[(10.0, 5, 1.0)] * 3)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=1, nrow=5, ncol=5, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfsto(gwf, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, 0), 10.0] for i in range(5)] +
                            [[(0, i, 4), 9.0] for i in range(5)])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, 2, 2), -5.0]])
    kw = dict(head_filerecord="gwf.hds", saverecord=[("HEAD", gwf_save)])
    if budget:
        kw.update(budget_filerecord="gwf.cbc", saverecord=[("HEAD", gwf_save), ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfoc(gwf, **kw)
    t = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims2, ["gwt"])
    flopy.mf6.ModflowGwtdis(t, **dis)
    flopy.mf6.ModflowGwtic(t, strt=0.0)
    flopy.mf6.ModflowGwtadv(t)
    flopy.mf6.ModflowGwtmst(t, porosity=0.3)
    flopy.mf6.ModflowGwtcnc(t, stress_period_data=[[(0, i, 0), 1.0] for i in range(5)])
    flopy.mf6.ModflowGwtssm(t)
    okw = dict(concentration_filerecord="gwt.ucn")
    if gwt_save:
        okw["saverecord"] = [("CONCENTRATION", "ALL")]
    flopy.mf6.ModflowGwtoc(t, **okw)
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    return sim


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=DEFAULT_EXE)
    ap.add_argument("--work", type=Path, default=DEFAULT_WORK)
    a = ap.parse_args(argv)
    res = {}
    for name, args in {"head_last": ("LAST", False, True), "head_all_budget": ("ALL", True, True),
                       "gwt_nosave": ("ALL", True, False)}.items():
        ws = fresh(a.work / "oc" / name)
        run(build(ws, a.exe, *args))
        hds = flopy.utils.HeadFile(str(ws / "gwf.hds"))
        ucn = ws / "gwt.ucn"
        res[name] = rnd({"head_times": [float(x) for x in hds.get_times()],
                         "cbc_exists": (ws / "gwf.cbc").exists(),
                         "ucn_bytes": ucn.stat().st_size if ucn.exists() else -1})
        print(name, res[name])
    save("oc", res)
    return res


if __name__ == "__main__":
    main()
