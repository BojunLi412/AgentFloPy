"""Minimal evidence for the mf6_behavior trap of MSU02: MST ignores BULK_DENSITY and DISTCOEF unless the SORPTION
keyword is present; MF6 writes a warning and terminates normally. 1-D column, constant source, front position after 400 d."""
import json
import shutil
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent


def run(keyword):
    ws = tempfile.mkdtemp(prefix="ev_")
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(400.0, 200, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f")
    i1 = flopy.mf6.ModflowIms(sim, filename="f.ims"); sim.register_ims_package(i1, ["f"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=100, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 1.99), ((0, 0, 99), 1.0)])   # q = 0.1 m/d
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    i2 = flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB", filename="t.ims"); sim.register_ims_package(i2, ["t"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=100, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=0.5, ath1=0.05)
    kw = dict(sorption="LINEAR") if keyword else {}
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25, bulk_density=1.7, distcoef=0.15, **kw)    # R = 1 + 1.7*0.15/0.25 = 2.02
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, 0, 0), 1.0)])
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, "\n".join(buf[-15:])
    c = flopy.utils.HeadFile(ws + "/t.ucn", text="CONCENTRATION").get_data()[0, 0]
    x50 = float(np.interp(0.5, c[::-1], (np.arange(100) + 0.5)[::-1]))
    warn = [l.strip() for l in open(ws + "/mfsim.lst") if "Sorption is not active" in l]
    normal = any("Normal termination" in l for l in buf)
    shutil.rmtree(ws, ignore_errors=True)
    return x50, warn, normal


if __name__ == "__main__":
    a, wa, na = run(True)
    b, wb, nb = run(False)
    out = {"front_position_m_with_SORPTION_keyword": a, "front_position_m_without_keyword": b,
           "expected_with_R_2.02_m": 0.1 / 0.25 * 400.0 / 2.02, "expected_without_retardation_m": 0.1 / 0.25 * 400.0,
           "warnings_without_keyword": wb, "normal_termination_without_keyword": nb}
    (HERE / "evidence.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
