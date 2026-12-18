"""Minimal evidence (MF6 6.8.1): in the DSP package ATH2, the transverse dispersivity in the vertical direction for
horizontal flow, defaults to ATH1 when it is not given; ATV acts on vertical flow only.
Horizontal flow in 10 layers, source in the top layer: the concentration that reaches the lower layers is the same
for (ATH1 = 1, ATV = 0.01) as for (ATH1 = 1, ATH2 = 1) and far higher than for (ATH1 = 1, ATH2 = 0.01).
"""
import json
import os
import shutil
import tempfile
from pathlib import Path

import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def _ws():
    d = os.environ.get("RD_TMP")
    return Path(tempfile.mkdtemp(prefix="ev_", dir=d if d and os.path.isdir(d) else None))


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
    res = {"ATH1_1__ATH2_0.01": dsp(ath2=0.01), "ATH1_1__ATV_0.01_only": dsp(atv=0.01), "ATH1_1__ATH2_1": dsp(ath2=1.0)}
    (HERE / "dsp_ath2.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
