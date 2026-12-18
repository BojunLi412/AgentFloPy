"""Minimal evidence for the two mf6_behavior traps of XSU07.
A. MST has separate first-order rates for the dissolved (DECAY) and the sorbed (DECAY_SORBED) phase. A closed cell with
   linear sorption (R = 2): remaining concentration after one dissolved-phase half-life when both rates are set, and when
   only DECAY carries the rate.
B. A multi-aquifer well (MAW) with MWT: the concentration of the pumped water is the MWT well concentration, the
   flow-weighted mix of the connected cells, not the concentration of either cell."""
import json
import shutil
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent
LAM = np.log(2.0) / 100.0


def batch(decay_sorbed):
    ws = tempfile.mkdtemp(prefix="ev_")
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(100.0, 400, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f")
    i1 = flopy.mf6.ModflowIms(sim, filename="f.ims"); sim.register_ims_package(i1, ["f"])
    kw = dict(nlay=1, nrow=1, ncol=2, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **kw)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 1.0), ((0, 0, 1), 1.0)])     # no flow
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    i2 = flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB", filename="t.ims"); sim.register_ims_package(i2, ["t"])
    flopy.mf6.ModflowGwtdis(gwt, **kw)
    flopy.mf6.ModflowGwtic(gwt, strt=1.0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25, sorption="LINEAR", bulk_density=1.0, distcoef=0.25, first_order_decay=True,
                            decay=LAM, decay_sorbed=decay_sorbed)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    c = float(flopy.utils.HeadFile(ws + "/t.ucn", text="CONCENTRATION").get_data()[0, 0, 0])
    shutil.rmtree(ws, ignore_errors=True)
    return c


def well():
    ws = tempfile.mkdtemp(prefix="ev_")
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True)
    i1 = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11, filename="f.ims"); sim.register_ims_package(i1, ["f"])
    kw = dict(nlay=2, nrow=1, ncol=3, delr=50.0, delc=50.0, top=20.0, botm=[10.0, 0.0])
    flopy.mf6.ModflowGwfdis(gwf, **kw)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=[10.0, 30.0], k33=1e-6)
    flopy.mf6.ModflowGwfic(gwf, strt=30.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((k, 0, j), 30.0) for k in (0, 1) for j in (0, 2)])
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=[(0, 0.15, 0.0, 30.0, "THIEM", 2)],
                            connectiondata=[(0, 0, (0, 0, 1), 20.0, 10.0, 0.0, 0.0), (0, 1, (1, 0, 1), 10.0, 0.0, 0.0, 0.0)],
                            perioddata={0: [(0, "RATE", -100.0)]}, pname="W")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    i2 = flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB", filename="t.ims"); sim.register_ims_package(i2, ["t"])
    flopy.mf6.ModflowGwtdis(gwt, **kw)
    flopy.mf6.ModflowGwtic(gwt, strt=[1.0, 5.0])
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, 0, j), 1.0) for j in range(3)] + [((1, 0, j), 5.0) for j in range(3)])
    flopy.mf6.ModflowGwtssm(gwt)
    mwt = flopy.mf6.ModflowGwtmwt(gwt, flow_package_name="W", packagedata=[(0, 0.0)], pname="WT")
    mwt.obs.initialize(filename="t.mwt.obs", digits=10, continuous={"w.csv": [("c", "concentration", (0,))]})
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    c = float(np.genfromtxt(ws + "/w.csv", delimiter=",", names=True)["C"])
    shutil.rmtree(ws, ignore_errors=True)
    return c


if __name__ == "__main__":
    out = {"A_remaining_after_100_d_decay_in_both_phases": batch(LAM), "A_remaining_decay_in_dissolved_phase_only": batch(0.0),
           "A_theory_both": 0.5, "A_theory_dissolved_only_R2": float(np.exp(-LAM * 100.0 / 2.0)),
           "B_cell_concentrations_layer1_layer2": [1.0, 5.0], "B_mwt_well_concentration": well(),
           "B_flow_weighted_mix_10_to_30": (10.0 * 1.0 + 30.0 * 5.0) / 40.0}
    (HERE / "evidence.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
