"""Minimal evidence (MF6 6.8.1): the MST package ignores DECAY / DECAY_SORBED / BULK_DENSITY / DISTCOEF unless the
options FIRST_ORDER_DECAY and SORPTION are given.  It only writes warnings to the listing file and ends with
Normal termination.

Model: closed box of one cell (no flow), initial concentration 100, half-life 100 d, 100 d simulated.
With the keywords the concentration halves; without them it stays at 100.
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


def run(keywords):
    d = os.environ.get("RD_TMP")
    ws = Path(tempfile.mkdtemp(prefix="ev_", dir=d if d and os.path.isdir(d) else None))
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(100.0, 100, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=2, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 1.0)])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=2, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=100.0)
    flopy.mf6.ModflowGwtadv(gwt)
    lam = np.log(2.0) / 100.0
    if keywords:
        flopy.mf6.ModflowGwtmst(gwt, porosity=0.3, first_order_decay=True, sorption="LINEAR", decay=lam,
                                decay_sorbed=lam, bulk_density=1.6, distcoef=0.2)
    else:
        flopy.mf6.ModflowGwtmst(gwt, porosity=0.3, decay=lam, decay_sorbed=lam, bulk_density=1.6, distcoef=0.2)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True)
    assert ok, (ws / "mfsim.lst").read_text()[-1500:]
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    c = float(u.get_data()[0, 0, 1])
    u.close()
    lst = (ws / "gwt.lst").read_text()
    warn = [ln.strip() for ln in lst.splitlines() if "WARNING" in ln]
    normal = "Normal termination" in (ws / "mfsim.lst").read_text()
    shutil.rmtree(ws, ignore_errors=True)
    return {"success": bool(ok), "normal_termination": normal, "conc_after_one_half_life": c, "warnings": warn}


if __name__ == "__main__":
    res = {"with_keywords": run(True), "arrays_without_keywords": run(False)}
    (HERE / "mst_keywords.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
