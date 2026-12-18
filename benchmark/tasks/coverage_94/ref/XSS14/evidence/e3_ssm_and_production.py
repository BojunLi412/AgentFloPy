"""Supporting evidence for XSS14 (leads of NOTES.md section 3; none of these is a listed trap of the task, they
are the reasons for sentences of the task text and for choices of the reference).

1-D model: 10 cells of 100 m x 100 m, water enters through a GHB in cell 1 and leaves by evapotranspiration (EVT)
in cells 6 to 10 (a terminal sink, like the playa).  Age = zero-order production of 1 yr/yr (MST, DECAY -1).

  A  reference: no SSM entry at all                      -> GHB inflow has age 0; ET removes water with the age of the
                                                            cell (finite steady ages)
  B  GHB with AUX age 500 (SSM AUX)                      -> every age 500 yr larger: the inflow carries its age
  C  EVT with AUX 0 and SSM AUXMIXED                     -> ET removes pure 'age-free' water: the age mass can not leave
                                                            and the age of the sink cells grows with the run time
  D  porosity 0.30 instead of 0.10                       -> ages x 3 (production is per volume of water; the travel
                                                            time scales with the porosity)
  E  convertible cells, water table below the cell top   -> storage and production use the saturated part of the cell;
                                                            a cell with icelltype 0 counts its full thickness even
                                                            when the head is below its top
  F  DECAY +1 instead of -1 with the inflow at age 500   -> not a silent error: the run does not converge (MF6 limits a
                                                            zero-order decay so that the value does not go negative)
Run: python e3_ssm_and_production.py   (writes e3_result.txt)
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import scratch, run_mf6, clean_binaries
import flopy

NC = 10


def run(tag, por=0.10, ghb_age=None, evt_mixed=False, decay=-1.0, convertible=False, top=10.0, perlen=1.0e9, nstp=3,
        must_converge=True):
    ws = scratch("XSS14", f"evidence_e3_{tag}")
    sim = flopy.mf6.MFSimulation(sim_name="e3", sim_ws=str(ws), exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, time_units="years", nper=1, perioddata=[(perlen, nstp, 1.0)])
    ims = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11, rcloserecord=[1e-8, "strict"],
                               outer_maximum=200, linear_acceleration="bicgstab", filename="f.ims")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True, newtonoptions="newton" if convertible else None)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=NC, delr=100.0, delc=100.0, top=top, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1 if convertible else 0, k=500.0)
    flopy.mf6.ModflowGwfic(gwf, strt=9.0)
    g = [((0, 0, 0), 9.5, 2000.0)] if ghb_age is None else [((0, 0, 0), 9.5, 2000.0, ghb_age)]
    flopy.mf6.ModflowGwfghb(gwf, pname="ghb", auxiliary=None if ghb_age is None else ["AGE"], stress_period_data={0: g})
    e = [((0, 0, j), 10.0, 0.2, 4.0) + ((0.0,) if evt_mixed else ()) for j in range(5, NC)]
    flopy.mf6.ModflowGwfevt(gwf, pname="evt", nseg=1, auxiliary=["AGE"] if evt_mixed else None, stress_period_data={0: e})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="f.hds", saverecord=[("HEAD", "LAST")])
    sim.register_ims_package(ims, ["f"])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=NC, delr=100.0, delc=100.0, top=top, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="upstream")
    flopy.mf6.ModflowGwtmst(gwt, porosity=por, zero_order_decay=True, decay=decay)
    src = ([("ghb", "AUX", "AGE")] if ghb_age is not None else []) + ([("evt", "AUXMIXED", "AGE")] if evt_mixed else [])
    flopy.mf6.ModflowGwtssm(gwt, sources=src or None)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "LAST")])
    ims2 = flopy.mf6.ModflowIms(sim, linear_acceleration="bicgstab", outer_dvclose=1e-9, inner_dvclose=1e-10,
                                outer_maximum=200, rcloserecord=[1e-10, "relative_rclose"], filename="t.ims")
    sim.register_ims_package(ims2, ["t"])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t", filename="ft.gwfgwt")
    sim.write_simulation(silent=True)
    run_mf6(ws, must_converge=must_converge)
    c = flopy.utils.HeadFile(str(ws / "t.ucn"), text="CONCENTRATION").get_data().ravel()
    h = flopy.utils.HeadFile(str(ws / "f.hds")).get_data().ravel()
    clean_binaries(ws)
    return c, h


if __name__ == "__main__":
    fmt = lambda c: " ".join(f"{v:9.1f}" for v in c[[0, 4, 5, 9]])
    L = ["ages (yr) in cells 1, 5, 6 and 10"]
    A, hA = run("A")
    L.append(f"A  no SSM entry                         {fmt(A)}")
    B, _ = run("B", ghb_age=500.0)
    L.append(f"B  GHB AUX age 500                      {fmt(B)}    B - A: {fmt(B - A)}")
    C1, _ = run("C1", evt_mixed=True, perlen=1.0e4, nstp=100)
    C2, _ = run("C2", evt_mixed=True, perlen=1.0e5, nstp=100)
    L.append(f"C  EVT AUXMIXED 0, run of 1e4 yr        {fmt(C1)}")
    L.append(f"C  EVT AUXMIXED 0, run of 1e5 yr        {fmt(C2)}    (no steady state: grows with the run time)")
    D, _ = run("D", por=0.30)
    L.append(f"D  porosity 0.30 (A has 0.10)           {fmt(D)}    D / A: " + " ".join(f"{v:6.3f}" for v in (D / A)[[0, 4, 5, 9]]))
    # E: the age of cell 1 is its water volume over the GHB inflow (upstream weighting, one cell)
    E, hE = run("E", convertible=True, top=30.0)
    Ef, hEf = run("Ef", convertible=False, top=30.0)
    qE, qEf = 2000.0 * (9.5 - hE[0]), 2000.0 * (9.5 - hEf[0])
    L.append(f"E  cells 30 m thick, convertible: head in cell 1 {hE[0]:.3f} m, age {E[0]:.3f} yr; "
             f"porosity x area x saturated thickness / inflow = {0.1 * 1e4 * hE[0] / qE:.3f} yr "
             f"(with the full 30 m: {0.1 * 1e4 * 30.0 / qE:.3f} yr)")
    L.append(f"   the same cells with icelltype 0:  head in cell 1 {hEf[0]:.3f} m, age {Ef[0]:.3f} yr; "
             f"porosity x area x 30 m / inflow = {0.1 * 1e4 * 30.0 / qEf:.3f} yr "
             f"(a non-convertible cell counts its full thickness although the head is below its top)")
    assert abs(E[0] / (0.1 * 1e4 * hE[0] / qE) - 1) < 1e-6 and abs(Ef[0] / (0.1 * 1e4 * 30.0 / qEf) - 1) < 1e-6
    try:
        F, _ = run("F", ghb_age=500.0, decay=1.0, must_converge=False)
        L.append(f"F  DECAY +1, inflow age 500             {fmt(F)}")
    except Exception as ex:
        L.append("F  DECAY +1, inflow age 500             the run stops: " + str(ex).strip().splitlines()[-1][:120])
    assert np.allclose(B - A, 500.0, rtol=1e-6) and np.allclose(D / A, 3.0, rtol=1e-6)
    assert C2[-1] > 5 * C1[-1] > 5 * A[-1]
    out = "\n".join(L)
    print(out)
    (Path(__file__).parent / "e3_result.txt").write_text(out + "\n")
