"""Minimal evidence (MF6 6.8.1) for two behaviours of the GWT MST package.
(1) A DECAY array (or DISTCOEF / BULK_DENSITY) without the option FIRST_ORDER_DECAY (or SORPTION) is ignored; MF6
    only writes a warning in the listing file and ends normally.
(2) With sorption and decay active, the sorbed phase has its own rate DECAY_SORBED (MF6 stops if it is missing);
    DECAY_SORBED = 0 means that only the dissolved phase decays.
Closed box (one cell, no flow), initial concentration 100, porosity 0.25, rate 0.01 per day, 100 days;
bulk density 1.7 and Kd 0.25 give a retardation factor of 2.7."""
import subprocess
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(**mst):
    ws = Path(tempfile.mkdtemp())
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(100.0, 1000, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f")
    i1 = flopy.mf6.ModflowIms(sim, filename="f.ims")
    sim.register_ims_package(i1, ["f"])
    flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=2, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 1.0)])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="c")
    i2 = flopy.mf6.ModflowIms(sim, filename="c.ims", linear_acceleration="BICGSTAB", outer_dvclose=1e-10, inner_dvclose=1e-10)
    sim.register_ims_package(i2, ["c"])
    flopy.mf6.ModflowGwtdis(gwt, nrow=1, ncol=2, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=100.0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25, **mst)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="c.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="c")
    sim.write_simulation(silent=True)
    r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
    if "Normal termination" not in r.stdout:
        err = [l.strip() for l in r.stdout.splitlines() if "DECAY_SORBED" in l or "decay and sorption" in l]
        return None, " ".join(err)[:120]
    c = float(flopy.utils.HeadFile(ws / "c.ucn", text="CONCENTRATION").get_data()[0, 0, 1])
    warn = [l.strip() for l in (ws / "mfsim.lst").read_text().splitlines() if "no affect" in l or "not active" in l]
    return c, " ".join(warn)[:140]


cases = {
    "decay 0.01 with FIRST_ORDER_DECAY": dict(first_order_decay=True, decay=0.01),
    "decay 0.01 without the option": dict(decay=0.01),
    "sorption + decay, DECAY_SORBED missing": dict(sorption="LINEAR", bulk_density=1.7, distcoef=0.25, first_order_decay=True, decay=0.01),
    "sorption + decay, DECAY_SORBED = DECAY": dict(sorption="LINEAR", bulk_density=1.7, distcoef=0.25, first_order_decay=True, decay=0.01, decay_sorbed=0.01),
    "sorption + decay, DECAY_SORBED = 0": dict(sorption="LINEAR", bulk_density=1.7, distcoef=0.25, first_order_decay=True, decay=0.01, decay_sorbed=0.0),
    "Kd and bulk density without SORPTION": dict(bulk_density=1.7, distcoef=0.25, first_order_decay=True, decay=0.01),
}
print(f"exact: exp(-1) x 100 = {100 * np.exp(-1):.3f};  decay of the dissolved phase only, R = 2.7: 100 exp(-1/2.7) = {100 * np.exp(-1 / 2.7):.3f}")
for name, kw in cases.items():
    c, msg = run(**kw)
    print(f"  {name:42s} c(100 d) = {'stopped' if c is None else f'{c:8.3f}'}   {msg}")
