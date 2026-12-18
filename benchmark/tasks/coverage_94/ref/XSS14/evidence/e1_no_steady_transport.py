"""Evidence for mf6_behavior trap 1 of XSS14: MODFLOW 6 transport is always transient.

A steady-state flow period does not give a steady-state age: the GWT model has no steady-state option (the MST
package always carries the storage term), so the simulated age can never exceed the elapsed simulation time.
Minimal model: a 1-D confined column, 20 cells of 100 m, steady flow q = 2 m/yr, porosity 0.25 (v = 8 m/yr),
zero-order production of 1 yr/yr.  Steady-state age at the centre of the last cell = 1950 m / 8 m/yr = 243.75 yr
(upstream weighting gives 250 yr = 20 cells x 12.5 yr).

  A  the time discretisation of a steady flow model as delivered (1 period, 1 step of 1 yr)   -> age <= 1 yr
  B  100 yr in 100 steps                                                                       -> age <= 100 yr
  C  10 000 yr in 100 steps                                                                    -> steady state
  D  one single step of 1e9 yr (implicit: the storage term vanishes)                           -> steady state
All four runs end with "Normal termination".
Run: python e1_no_steady_transport.py   (writes e1_result.txt)
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import scratch, run_mf6, clean_binaries
import flopy


def run(tag, perlen, nstp):
    ws = scratch("XSS14", f"evidence_e1_{tag}")
    sim = flopy.mf6.MFSimulation(sim_name="e1", sim_ws=str(ws), exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, time_units="years", nper=1, perioddata=[(perlen, nstp, 1.0)])
    ims = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=[1e-8, "strict"], filename="f.ims")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=20, delr=100.0, delc=1.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=100.0)
    flopy.mf6.ModflowGwfic(gwf, strt=20.0)
    # q = 2 m/yr through 10 m2: injection of 20 m3/yr on the left, fixed head on the right
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [((0, 0, 0), 20.0)]})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((0, 0, 19), 20.0)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="f.hds", saverecord=[("HEAD", "LAST")])
    sim.register_ims_package(ims, ["f"])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=20, delr=100.0, delc=1.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="upstream")
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25, zero_order_decay=True, decay=-1.0)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "LAST")])
    ims2 = flopy.mf6.ModflowIms(sim, linear_acceleration="bicgstab", outer_dvclose=1e-9, inner_dvclose=1e-10,
                                rcloserecord=[1e-10, "relative_rclose"], filename="t.ims")
    sim.register_ims_package(ims2, ["t"])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t", filename="ft.gwfgwt")
    sim.write_simulation(silent=True)
    run_mf6(ws)
    c = flopy.utils.HeadFile(str(ws / "t.ucn"), text="CONCENTRATION").get_data().ravel()
    clean_binaries(ws)
    return c


if __name__ == "__main__":
    lines = ["case                                   age in cell 1 (yr)   age in cell 20 (yr)   max age (yr)"]
    res = {}
    for tag, perlen, nstp in (("A_delivered_tdis_1yr", 1.0, 1), ("B_100yr", 100.0, 100), ("C_10000yr", 1.0e4, 100),
                              ("D_one_step_1e9yr", 1.0e9, 1)):
        c = run(tag, perlen, nstp)
        res[tag] = c
        lines.append(f"{tag:38s} {c[0]:14.4f} {c[-1]:20.4f} {c.max():14.4f}")
    assert res["A_delivered_tdis_1yr"].max() <= 1.0 and res["B_100yr"].max() <= 100.0
    assert abs(res["C_10000yr"][-1] - 250.0) < 0.01 and abs(res["D_one_step_1e9yr"][-1] - 250.0) < 0.01
    lines.append("steady state (upstream, 20 cells x 100 m x 0.25 / 2 m/yr = 12.5 yr per cell): 12.5 yr and 250 yr")
    lines.append("=> the age of a GWT run is capped by the elapsed time; a steady flow period does not make transport steady;")
    lines.append("   one very long implicit step (or a run several times longer than the oldest age) gives the steady state.")
    out = "\n".join(lines)
    print(out)
    (Path(__file__).parent / "e1_result.txt").write_text(out + "\n")
