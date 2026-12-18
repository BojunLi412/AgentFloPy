"""Minimal evidence for mf6_behavior trap 1 of XSS13 (MF6 6.8.1): which dispersivity spreads solute across the layers
when the water moves along them.

Vertical section, 1 row x 60 columns x 21 layers (10 ft x 2 ft cells), uniform horizontal flow of 1 ft/d (porosity
0.25, K 25 ft/d, gradient 0.01). A constant concentration of 1 in the middle layer of the inflow column. After the
plume is steady the vertical spread at x = 105 ft is measured as the standard deviation of the profile.
Theory for a transverse dispersivity a: sigma = sqrt(2 a x), i.e. 4.6 ft for a = 0.1 ft and 14.5 ft for a = 1 ft
(the section is 42 ft thick; a uniform profile has a standard deviation of 12.1 ft).

  case A  ALH 10, ATH1 1, ATV 0.1            (ATH2 not given)
  case B  ALH 10, ATH1 1, ATH2 0.1, ATV 0.1
Result: case A spreads the plume exactly like ATH2 = 1 (case C); ATV has no effect on horizontally moving water
(case D = case B). Only an explicit ATH2 gives the stated vertical transverse dispersivity."""
import sys
from pathlib import Path
import numpy as np
import flopy
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import common as C

OUT = [__doc__, ""]


def run(tag, **dsp):
    ws = C.scratch("XSS13", "ev_" + tag)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(C.MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0e6, 1, 1.0)])
    nlay, ncol = 21, 60
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f")
    ims = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10, filename="f.ims")
    sim.register_ims_package(ims, ["f"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=ncol, delr=10.0, delc=1.0, top=42.0, botm=[42.0 - 2.0 * (k + 1) for k in range(nlay)])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=25.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    chd = [[(k, 0, 0), 5.9] for k in range(nlay)] + [[(k, 0, ncol - 1), 0.0] for k in range(nlay)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    imt = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11, linear_acceleration="BICGSTAB", filename="t.ims")
    sim.register_ims_package(imt, ["t"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=1, ncol=ncol, delr=10.0, delc=1.0, top=42.0, botm=[42.0 - 2.0 * (k + 1) for k in range(nlay)])
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM")
    flopy.mf6.ModflowGwtdsp(gwt, **dsp)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25)
    flopy.mf6.ModflowGwtssm(gwt, sources=[[]])
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[[(10, 0, 0), 1.0]])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    sim.write_simulation(silent=True)
    C.run_mf6(ws)
    c = flopy.utils.HeadFile(str(ws / "t.ucn"), text="CONCENTRATION").get_data()[:, 0, 10]
    z = 42.0 - 2.0 * (np.arange(nlay) + 0.5)
    m = c.sum()
    sd = float(np.sqrt((c * (z - 21.0) ** 2).sum() / m))
    C.clean_binaries(ws)
    return sd, float(c.max() / c.min())


a = run("athA", alh=10.0, ath1=1.0, atv=0.1)
b = run("athB", alh=10.0, ath1=1.0, ath2=0.1, atv=0.1)
c = run("athC", alh=10.0, ath1=1.0, ath2=1.0, atv=0.1)
d = run("athD", alh=10.0, ath1=1.0, ath2=0.1, atv=1.0)
for nm, r in (("A  ATH1 1, ATV 0.1 (ATH2 default)", a), ("B  ATH1 1, ATH2 0.1, ATV 0.1", b), ("C  ATH1 1, ATH2 1, ATV 0.1", c), ("D  ATH1 1, ATH2 0.1, ATV 1", d)):
    OUT.append(f"{nm:36s} std of the vertical profile at x = 105 ft: {r[0]:6.2f} ft   max/min concentration in the profile: {r[1]:10.1f}")
txt = "\n".join(OUT)
print(txt)
assert abs(a[0] - c[0]) < 1e-6 and abs(b[0] - d[0]) < 0.3 and b[0] < a[0] - 1.0
(Path(__file__).resolve().parent / "ath2_default.txt").write_text(txt + "\n")
