"""Minimal evidence for the two MF6 behaviours XRD06 depends on (MF6 6.8.1).  Writes mf6_behaviours.json.

A. Mover without well transport.  An extraction well and an injection well (MAW), the mover (MVR) sends all
   pumped water to the injection well, the transport model has the MVT package.  The aquifer starts at C = 100
   around the extraction well and at 0 around the injection well.
     with MWT:    the injection cell receives the pumped concentration;
     without MWT: Normal termination, no warning, the injection cell stays at 0 (the moved water is clean).
   (Without MVT, MF6 stops with an error, so that case is not silent.)
B. DSP: ATH2 (transverse vertical dispersivity for horizontal flow) defaults to ATH1; ATV acts on vertical
   flow only.  Same test as in ref/XRD05/evidence.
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


def mover(mwt):
    ws = _ws()
    sim = flopy.mf6.MFSimulation(sim_name="t", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(200.0, 40, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    sim.register_ims_package(flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-9, inner_dvclose=1e-10,
                                                  rcloserecord=1e-8, linear_acceleration="BICGSTAB"), ["gwf"])
    g = dict(nlay=1, nrow=11, ncol=31, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **g)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=20.0)
    chd = [((0, i, j), 20.0) for i in range(11) for j in (0, 30)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=2, mover=True,
                            packagedata=[(0, 0.15, 0.0, 20.0, "THIEM", 1), (1, 0.15, 0.0, 20.0, "THIEM", 1)],
                            connectiondata=[(0, 0, (0, 5, 20), 10.0, 0.0, -999.0, -999.0),
                                            (1, 0, (0, 5, 8), 10.0, 0.0, -999.0, -999.0)],
                            perioddata=[(0, "RATE", -50.0), (1, "RATE", 0.0)], pname="MAW")
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=1, maxpackages=1, packages=[("MAW",)],
                            perioddata=[("MAW", 0, "MAW", 1, "FACTOR", 1.0)])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    sim.register_ims_package(flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB",
                                                  outer_dvclose=1e-7, inner_dvclose=1e-8, outer_maximum=200), ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **g)
    c0 = np.zeros((1, 11, 31))
    c0[0, :, 16:] = 100.0
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25)
    flopy.mf6.ModflowGwtssm(gwt)
    if mwt:
        flopy.mf6.ModflowGwtmwt(gwt, packagedata=[(0, 0.0), (1, 0.0)], pname="MAW", flow_package_name="MAW")
    flopy.mf6.ModflowGwtmvt(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    c = u.get_data()
    u.close()
    lst = (ws / "gwt.lst").read_text()
    out = {"conc_injection_cell": float(c[0, 5, 8]), "conc_extraction_cell": float(c[0, 5, 20]),
           "normal_termination": "Normal termination" in (ws / "mfsim.lst").read_text(),
           "warnings_in_listing": [ln.strip() for ln in lst.splitlines() if "WARNING" in ln]}
    shutil.rmtree(ws, ignore_errors=True)
    return out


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
    res = {"A_mover": {"MVR_MVT_with_MWT": mover(True), "MVR_MVT_without_MWT": mover(False)},
           "B_dsp": {"ATH1_1__ATH2_0.01": dsp(ath2=0.01), "ATH1_1__ATV_0.01_only": dsp(atv=0.01),
                     "ATH1_1__ATH2_1": dsp(ath2=1.0)}}
    (HERE / "mf6_behaviours.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
