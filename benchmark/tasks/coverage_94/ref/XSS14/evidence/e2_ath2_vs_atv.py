"""Evidence for mf6_behavior trap 2 of XSS14: which MF6 dispersivity is the "vertical transverse dispersivity".

For water that flows horizontally, spreading in the vertical direction is controlled by ATH2 of the DSP package.
ATV acts only where the flow itself is vertical.  If ATH2 is not given, MF6 sets ATH2 = ATH1 (gwt-dsp.f90), so a
setup with ALH, ATH1 and ATV (the textbook triple alpha_L, alpha_TH, alpha_TV) silently uses the horizontal
transverse dispersivity for vertical spreading.

Minimal model: vertical cross-section 2000 m x 100 m (80 columns of 25 m, 50 layers of 2 m), uniform horizontal
flow, a conservative tracer that enters with concentration 1 in the lower half of the inflow face and 0 in the
upper half.  Steady state; the width of the mixing zone at x = 787.5 m is read as the vertical distance between
the 16 % and the 84 % concentration levels (= 2 sigma, with sigma = sqrt(2 alpha_TV x) for a line source).
  A  ALH 5, ATH1 0.5, ATH2 0.05          (correct mapping, alpha_TV = 0.05 m)
  B  ALH 5, ATH1 0.5, ATV 0.05           (ATH2 left out)
  C  ALH 5, ATH1 0.5, ATH2 0.5           (what B really is)
Run: python e2_ath2_vs_atv.py   (writes e2_result.txt)
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import scratch, run_mf6, clean_binaries
import flopy

NLAY, NCOL, DZ, DX = 50, 80, 2.0, 25.0


def run(tag, **dsp):
    ws = scratch("XSS14", f"evidence_e2_{tag}")
    sim = flopy.mf6.MFSimulation(sim_name="e2", sim_ws=str(ws), exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, time_units="years", nper=1, perioddata=[(1.0e9, 2, 1.0)])
    ims = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=[1e-8, "strict"], filename="f.ims")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True)
    botm = [100.0 - DZ * (k + 1) for k in range(NLAY)]
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=1, ncol=NCOL, delr=DX, delc=1.0, top=100.0, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=100.0)
    flopy.mf6.ModflowGwfic(gwf, strt=110.0)
    left = [((k, 0, 0), 112.0, 1.0 if k >= NLAY // 2 else 0.0) for k in range(NLAY)]
    right = [((k, 0, NCOL - 1), 110.0, 0.0) for k in range(NLAY)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["C"], stress_period_data={0: left + right})
    sim.register_ims_package(ims, ["f"])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    flopy.mf6.ModflowGwtdis(gwt, nlay=NLAY, nrow=1, ncol=NCOL, delr=DX, delc=1.0, top=100.0, botm=botm)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="upstream")
    flopy.mf6.ModflowGwtdsp(gwt, **dsp)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("chd_0", "AUX", "C")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "LAST")])
    ims2 = flopy.mf6.ModflowIms(sim, linear_acceleration="bicgstab", outer_dvclose=1e-9, inner_dvclose=1e-10,
                                rcloserecord=[1e-10, "relative_rclose"], filename="t.ims")
    sim.register_ims_package(ims2, ["t"])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t", filename="ft.gwfgwt")
    sim.write_simulation(silent=True)
    run_mf6(ws)
    c = flopy.utils.HeadFile(str(ws / "t.ucn"), text="CONCENTRATION").get_data()[:, 0, :]
    clean_binaries(ws)
    return c


def width(c, j):
    """Vertical distance between the 16 % and 84 % levels of the profile in column j (m)."""
    z = 100.0 - DZ * (np.arange(NLAY) + 0.5)           # cell-centre elevations, top to bottom
    prof = c[:, j]                                      # increases downward
    z16 = np.interp(0.16, prof, z)
    z84 = np.interp(0.84, prof, z)
    return z16 - z84


if __name__ == "__main__":
    j = 31                                              # column centred at x = 787.5 m
    x = DX * (j + 0.5)
    A = run("A_ath2", alh=5.0, ath1=0.5, ath2=0.05)
    B = run("B_atv_only", alh=5.0, ath1=0.5, atv=0.05)
    C = run("C_ath2_eq_ath1", alh=5.0, ath1=0.5, ath2=0.5)
    wA, wB, wC = width(A, j), width(B, j), width(C, j)
    lines = [f"width of the mixing zone (16 % to 84 %) at x = {x:.1f} m",
             f"A  ALH 5, ATH1 0.5, ATH2 0.05 : {wA:7.2f} m   (line-source theory 2*sqrt(2*0.05*x) = {2 * np.sqrt(2 * 0.05 * x):.2f} m)",
             f"B  ALH 5, ATH1 0.5, ATV 0.05  : {wB:7.2f} m   (theory with alpha = 0.5 m: {2 * np.sqrt(2 * 0.5 * x):.2f} m)",
             f"C  ALH 5, ATH1 0.5, ATH2 0.5  : {wC:7.2f} m",
             f"max |B - C| over all cells    : {np.abs(B - C).max():.2e}",
             "=> ATV has no effect on horizontally flowing water; without ATH2 the vertical spreading uses ATH1."]
    assert np.abs(B - C).max() < 1e-6 and wB > 2.0 * wA and abs(wA / (2 * np.sqrt(2 * 0.05 * x)) - 1) < 0.1 and abs(wB / (2 * np.sqrt(2 * 0.5 * x)) - 1) < 0.1
    out = "\n".join(lines)
    print(out)
    (Path(__file__).parent / "e2_result.txt").write_text(out + "\n")
