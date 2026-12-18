"""Minimal evidence for the three MF6 behaviours XRD05 depends on (MF6 6.8.1).  Writes mf6_behaviours.json.

A. TVK: a new K does not change the vertical conductivity.  Two cells on top of each other, head 10 above and
   0 below, K = 1.  In period 2 TVK sets K of the upper cell to 1e-4.  The vertical flow stays 2.0 whether K33 was
   absent from NPF, given explicitly or given as a ratio (K33OVERK); it drops only if TVK also lists K33.
   (Side observation kept here: a TVK change of K next to an HFB face removes the barrier in confined cells.)
B. No MWT: an open borehole (MAW, rate 0) connects an upper aquifer (C = 100) with a lower one (C = 0).  With MWT
   the lower aquifer receives the borehole water at about 100; without MWT the run ends normally and the borehole
   delivers water of concentration zero.
C. DSP: ATH2, the transverse dispersivity in the vertical direction for horizontal flow, defaults to ATH1 when it
   is not given (ATV is used for vertical flow only).  Horizontal flow in 10 layers, source in the top layer:
   the concentration that reaches the lowest layer is the same for (ATH1 = 1, ATV = 0.01) as for
   (ATH1 = 1, ATH2 = 1) and far higher than for (ATH1 = 1, ATH2 = 0.01).
"""
import json
import os
import shutil
import tempfile
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def _ws():
    d = os.environ.get("RD_TMP")
    return Path(tempfile.mkdtemp(prefix="ev_", dir=d if d and os.path.isdir(d) else None))


def _chd_in(ws):
    cbc = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
    q = [float(r["q"][r["q"] > 0].sum()) for r in cbc.get_data(text="CHD")]
    cbc.close()
    shutil.rmtree(ws, ignore_errors=True)
    return q


def tvk_vertical(mode, tvk_k33=False):
    ws = _ws()
    sim = flopy.mf6.MFSimulation(sim_name="t", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    sim.register_ims_package(flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11, rcloserecord=1e-9), ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=1, ncol=1, delr=1.0, delc=1.0, top=10.0, botm=[5.0, 0.0])
    kw = {}
    if mode == "k33_explicit":
        kw["k33"] = 1.0
    if mode == "k33overk":
        kw.update(k33=1.0, k33overk=True)
    npf = flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0, **kw)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 10.0), ((1, 0, 0), 0.0)])
    pd_ = [((0, 0, 0), "K", 1e-4)] + ([((0, 0, 0), "K33", 1e-4)] if tvk_k33 else [])
    flopy.mf6.ModflowUtltvk(npf, perioddata={1: pd_})
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    return _chd_in(ws)


def tvk_hfb(with_tvk):
    ws = _ws()
    sim = flopy.mf6.MFSimulation(sim_name="t", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    sim.register_ims_package(flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11, rcloserecord=1e-9), ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=10, delr=1.0, delc=1.0, top=10.0, botm=0.0)
    npf = flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 10.0), ((0, 0, 9), 5.0)])
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=[((0, 0, 4), (0, 0, 5), 1e-6)])
    if with_tvk:
        flopy.mf6.ModflowUtltvk(npf, perioddata={1: [((0, 0, 4), "K", 100.0), ((0, 0, 5), "K", 100.0)]})
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    return _chd_in(ws)


def borehole(mwt):
    ws = _ws()
    sim = flopy.mf6.MFSimulation(sim_name="t", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(100.0, 20, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    sim.register_ims_package(flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-9, inner_dvclose=1e-10,
                                                  rcloserecord=1e-8, linear_acceleration="BICGSTAB"), ["gwf"])
    nlay, nrow, ncol = 3, 11, 11
    kw = dict(nlay=nlay, nrow=nrow, ncol=ncol, delr=20.0, delc=20.0, top=30.0, botm=[15.0, 10.0, 0.0])
    flopy.mf6.ModflowGwfdis(gwf, **kw)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=[20.0, 0.01, 200.0], k33=[2.0, 0.001, 20.0])
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    chd = [((0, i, j), 12.0) for i in range(nrow) for j in (0, ncol - 1)]
    chd += [((2, i, j), 8.0) for i in range(nrow) for j in (0, ncol - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=[(0, 0.25, 0.0, 10.0, "THIEM", 2)],
                            connectiondata=[(0, 0, (0, 5, 5), 25.0, 15.0, -999.0, -999.0),
                                            (0, 1, (2, 5, 5), 8.0, 0.0, -999.0, -999.0)],
                            perioddata=[(0, "RATE", 0.0)], pname="MAW", save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    sim.register_ims_package(flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB"), ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **kw)
    c0 = np.zeros((nlay, nrow, ncol))
    c0[0] = 100.0
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtssm(gwt)
    if mwt:
        flopy.mf6.ModflowGwtmwt(gwt, packagedata=[(0, 0.0)], pname="MAW", flow_package_name="MAW")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    cbc = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
    q = [float(v) for v in cbc.get_data(text="MAW")[0]["q"]]
    cbc.close()
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    c = float(u.get_data()[2, 5, 5])
    u.close()
    normal = "Normal termination" in (ws / "mfsim.lst").read_text()
    shutil.rmtree(ws, ignore_errors=True)
    return {"borehole_flows_upper_lower": q, "conc_lower_aquifer_at_borehole": c, "normal_termination": normal}


def dsp(**kw):
    ws = _ws()
    sim = flopy.mf6.MFSimulation(sim_name="t", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(2000.0, 200, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    sim.register_ims_package(flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-9, inner_dvclose=1e-10,
                                                  rcloserecord=1e-8), ["gwf"])
    nlay, ncol = 10, 50
    g = dict(nlay=nlay, nrow=1, ncol=ncol, delr=2.0, delc=1.0, top=10.0, botm=[9.0 - k for k in range(nlay)])
    flopy.mf6.ModflowGwfdis(gwf, **g)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    chd = [((k, 0, 0), 1.0) for k in range(nlay)] + [((k, 0, ncol - 1), 0.0) for k in range(nlay)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    sim.register_ims_package(flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB"), ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **g)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=1.0, ath1=1.0, diffc=0.0, **kw)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, 0, 1), 100.0)])
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    c = u.get_data()
    u.close()
    shutil.rmtree(ws, ignore_errors=True)
    return {"conc_layer5_column40": float(c[4, 0, 39]), "conc_layer10_column40": float(c[9, 0, 39])}


if __name__ == "__main__":
    res = {
        "A_tvk_vertical_flow_by_period": {
            "K33_not_in_NPF__TVK_K_only": tvk_vertical("k33_not_given"),
            "K33_explicit__TVK_K_only": tvk_vertical("k33_explicit"),
            "K33OVERK__TVK_K_only": tvk_vertical("k33overk"),
            "K33_explicit__TVK_K_and_K33": tvk_vertical("k33_explicit", tvk_k33=True),
        },
        "A_side_observation_hfb_flow_by_period": {"HFB_only": tvk_hfb(False), "HFB_and_TVK_on_both_neighbours": tvk_hfb(True)},
        "B_open_borehole": {"with_MWT": borehole(True), "without_MWT": borehole(False)},
        "C_dsp": {"ATH1_1__ATH2_0.01": dsp(ath2=0.01), "ATH1_1__ATV_0.01_only": dsp(atv=0.01),
                  "ATH1_1__ATH2_1": dsp(ath2=1.0)},
    }
    (HERE / "mf6_behaviours.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
