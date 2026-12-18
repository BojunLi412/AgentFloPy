"""Minimal evidence for the mf6_behavior trap of HSU03: for horizontally flowing water the vertical spreading is ATH2;
ATV is not used; ATH2 defaults to ATH1. Uniform horizontal flow in a vertical section, a thin source layer at the
inflow face; vertical standard deviation of the plume 150 m downstream for three ways of entering the dispersivities."""
import json
import shutil
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent
NLAY, NCOL, DX, DZ = 40, 60, 5.0, 0.5


def run(**dsp):
    ws = tempfile.mkdtemp(prefix="ev_")
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(4000.0, 200, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f")
    i1 = flopy.mf6.ModflowIms(sim, filename="f.ims"); sim.register_ims_package(i1, ["f"])
    botm = [20.0 - DZ * (k + 1) for k in range(NLAY)]
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=1, ncol=NCOL, delr=DX, delc=1.0, top=20.0, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=30.0)
    chd = [((k, 0, 0), 30.0) for k in range(NLAY)] + [((k, 0, NCOL - 1), 30.0 - 0.01 * DX * (NCOL - 1)) for k in range(NLAY)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    i2 = flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB", filename="t.ims"); sim.register_ims_package(i2, ["t"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=NLAY, nrow=1, ncol=NCOL, delr=DX, delc=1.0, top=20.0, botm=botm)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=3.0, **dsp)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((k, 0, 0), 1.0) for k in (19, 20)])
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    c = flopy.utils.HeadFile(ws + "/t.ucn", text="CONCENTRATION").get_data()[:, 0, 30]
    z = 20.0 - DZ * (np.arange(NLAY) + 0.5)
    zm = (c * z).sum() / c.sum()
    sd = float(np.sqrt((c * (z - zm) ** 2).sum() / c.sum()))
    shutil.rmtree(ws, ignore_errors=True)
    return sd


if __name__ == "__main__":
    out = {"vertical_sd_m_ath1_0.3_atv_0.03 (MT3D habit)": run(ath1=0.3, atv=0.03),
           "vertical_sd_m_ath1_0.3_ath2_0.03": run(ath1=0.3, ath2=0.03),
           "vertical_sd_m_ath1_0.3_ath2_0.3": run(ath1=0.3, ath2=0.3),
           "theory_sqrt(2*alpha*x)_alpha_0.03_m": float(np.sqrt(2 * 0.03 * 152.5)),
           "theory_sqrt(2*alpha*x)_alpha_0.3_m": float(np.sqrt(2 * 0.3 * 152.5)),
           "reading": "giving ATV does nothing for horizontal flow: the plume spreads vertically as with ATH2 = ATH1 = 0.3 m"}
    (HERE / "evidence.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
