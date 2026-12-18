"""Evidence for the DSP behaviour used in HSC03 (MF6 6.8.1): in a vertical cross-section with horizontal flow the
vertical spreading of solute is governed by ATH2. ATV applies to vertical flow only, and ATH2 defaults to ATH1 when it
is not given.

Cross-section 200 m x 10 m (1 row, 100 columns of 2 m, 20 layers of 0.5 m), uniform horizontal flow of 0.1 m/d seepage
velocity, constant concentration 1 in the upper half of the inflow face. No diffusion. Reports the thickness of the
mixing zone (distance between the 0.16 and 0.84 isolines) at x = 150 m after steady state for
 (a) ALH 2, ATH1 0.2, ATH2 0.02, ATV 0.02      (b) ALH 2, ATH1 0.2, ATV 0.02 (ATH2 not given).
Theory: thickness = 2 * sqrt(2 * alpha_T * x) = 4.9 m for alpha_T = 0.02 m and 15.5 m (limited by the 10 m section)
for alpha_T = 0.2 m."""
import shutil, tempfile
from pathlib import Path
import numpy as np
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(ath2):
    ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
    nlay, ncol, dx, dz = 20, 100, 2.0, 0.5
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(20000.0, 100, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    i1 = flopy.mf6.ModflowIms(sim, filename="f.ims", outer_dvclose=1e-9, inner_dvclose=1e-10)
    i2 = flopy.mf6.ModflowIms(sim, filename="t.ims", linear_acceleration="bicgstab", outer_dvclose=1e-8, inner_dvclose=1e-9)
    sim.register_ims_package(i1, ["gwf"]); sim.register_ims_package(i2, ["gwt"])
    botm = -dz * (np.arange(nlay) + 1)
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=0.0, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    # gradient for v = 0.1 m/d with n = 0.25: q = 0.025 m/d = K i -> i = 0.0025
    chd = [[(k, 0, 0), 0.0025 * (ncol - 1) * dx, 1.0 if k < nlay // 2 else 0.0] for k in range(nlay)] + [[(k, 0, ncol - 1), 0.0, 0.0] for k in range(nlay)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONCENTRATION"], stress_period_data=chd, pname="chd")
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=0.0, botm=botm)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    kw = dict(alh=2.0, ath1=0.2, atv=0.02)
    if ath2 is not None:
        kw["ath2"] = ath2
    flopy.mf6.ModflowGwtdsp(gwt, **kw)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("chd", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    uc = flopy.utils.HeadFile(ws / "gwt.ucn", text="CONCENTRATION")
    c = uc.get_data()[:, 0, 75]          # x = 151 m
    uc.close()
    shutil.rmtree(ws, ignore_errors=True)
    z = botm + dz / 2
    z84 = np.interp(0.84, c[::-1], z[::-1]) if c.max() > 0.84 else float("nan")
    z16 = np.interp(0.16, c[::-1], z[::-1]) if c.min() < 0.16 else float("nan")
    return z84 - z16, c


for label, a in (("ATH2 = 0.02 given        ", 0.02), ("ATH2 not given (-> ATH1)", None)):
    w, c = run(a)
    print(label, "mixing-zone thickness at x = 151 m: %.2f m   (c at top %.3f, at bottom %.3f)" % (w, c[0], c[-1]))
