"""Minimal evidence for the XPS04 mf6_behavior traps (single-layer hot-water injection through a MAW,
GWF + GWE + VSC (+ BUY), 41 x 41 telescoping grid, 10 days).
  (a) MWE 'TEMPERATURE 60' for an active well is ignored -> injected water enters at 0 C; 'RATE 60' works.
  (b) VSC NONLINEAR only acts on the species named like TEMPERATURE_SPECIES_NAME (default TEMPERATURE):
      species 'TEMP' -> no viscosity change at all (same as no VSC).
  (c) BUY: the MAW head is the point-water level of the well-bore fluid; without an aux giving the well-bore
      fluid temperature (or DENSITY) BUY uses the reference density for the column.
Run: python evidence_hot_injection.py  -> evidence_hot_injection.txt (used by T1, T3, T4)"""
import os
import shutil

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))


def run(tag, mwe="RATE", species="TEMPERATURE", vsc=True, buy=False, maw_aux=True):
    ws = os.path.join(HERE, "ev_" + tag)
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 20, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    imsf = flopy.mf6.ModflowIms(sim, pname="imsf", filename="gwf.ims", complexity="complex")
    sim.register_solution_package(imsf, ["gwf"])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    imse = flopy.mf6.ModflowIms(sim, pname="imse", filename="gwe.ims", complexity="complex",
                                linear_acceleration="bicgstab")
    sim.register_solution_package(imse, ["gwe"])
    n = 41
    d = np.ones(n) * 10.0
    d[18:23] = 2.0
    for m, cls in ((gwf, flopy.mf6.ModflowGwfdis), (gwe, flopy.mf6.ModflowGwedis)):
        cls(m, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=-100.0, botm=[-120.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=5.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, transient={0: True})
    if vsc:
        flopy.mf6.ModflowGwfvsc(gwf, viscref=1.138e-3, thermal_formulation="nonlinear", nviscspecies=1,
                                packagedata=[(0, 0.0, 15.0, "gwe", species)])
    if buy:
        flopy.mf6.ModflowGwfbuy(gwf, denseref=999.1, nrhospecies=1,
                                packagedata=[(0, -0.3533, 15.0, "gwe", species)])
    chd = [[(0, i, j), 0.0, 15.0] for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=[species], pname="CHD")
    aux = [60.0] if maw_aux else []
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=[[0, 0.15, -120.0, 0.0, "THIEM", 1] + aux],
                            connectiondata=[[0, 0, (0, 20, 20), -100.0, -120.0, 0.0, 0.0]],
                            perioddata=[[0, "RATE", 1000.0]], head_filerecord="maw.hds", pname="MAW",
                            **({"auxiliary": [species]} if maw_aux else {}))
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    flopy.mf6.ModflowGweic(gwe, strt=15.0)
    flopy.mf6.ModflowGweest(gwe, porosity=0.25, heat_capacity_solid=840.0, density_solid=2650.0)
    flopy.mf6.ModflowGweadv(gwe, scheme="tvd")
    flopy.mf6.ModflowGwecnd(gwe, alh=1.0, ath1=0.1, ktw=0.6 * 86400, kts=2.5 * 86400)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", species)])
    flopy.mf6.ModflowGwemwe(gwe, flow_package_name="MAW", packagedata=[[0, 15.0, 1e-6, 1.0]],
                            mweperioddata={0: [[0, mwe, 60.0]]}, pname="MWE")
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, out = sim.run_simulation(silent=True)
    assert ok, out[-10:]
    hm = flopy.utils.HeadFile(os.path.join(ws, "maw.hds"), text="HEAD")
    t = flopy.utils.HeadFile(os.path.join(ws, "gwe.ucn"), text="TEMPERATURE").get_data()
    return float(hm.get_data(totim=hm.get_times()[-1]).ravel()[0]), float(t[0, 20, 21])


if __name__ == "__main__":
    rows = [("(a) MWE RATE 60", dict()), ("(a) MWE TEMPERATURE 60", dict(mwe="TEMPERATURE")),
            ("(b) VSC species TEMPERATURE", dict()), ("(b) VSC species TEMP", dict(species="TEMP")),
            ("(b) no VSC", dict(vsc=False)),
            ("(c) BUY, MAW aux temperature 60", dict(buy=True)), ("(c) BUY, no MAW aux", dict(buy=True, maw_aux=False))]
    lines = []
    for i, (tag, kw) in enumerate(rows):
        h, tc = run(f"c{i}", **kw)
        lines.append(f"{tag:34s}: MAW head {h:7.3f} m, temperature next to the well {tc:6.2f} C")
    lines.append("Result: (a) TEMPERATURE keyword -> 0 C injection; (b) species TEMP == no VSC; (c) the well-bore "
                 "water level changes when BUY does not know the well-bore fluid temperature.")
    txt = "\n".join(lines)
    print(txt)
    with open(os.path.join(HERE, "evidence_hot_injection.txt"), "w") as f:
        f.write(txt + "\n")
