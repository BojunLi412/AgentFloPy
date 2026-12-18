"""Shared single-cell CSUB evidence model (used by T1/T2/T3 evidence scripts).
One confined cell (top 0, bottom -100 m, 100 x 100 m), a 20-m no-delay interbed (Skv=1e-3, Ske=1e-5 1/m),
initial head h0 (default 0 m).  Over 1000 days the head is lowered linearly by dd (default 40 m) by the chosen mechanism.
Returns the final interbed compaction (m)."""
import os
import shutil

import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(ws, mech="ghb", head_based=True, pcs0=0.0, opts=None, nstp=100, dd=40.0, h0=0.0):
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1000.0, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, pname="ims", filename="gwf.ims", complexity="complex", outer_dvclose=1e-7)
    sim.register_solution_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=100.0, delc=100.0, top=0.0, botm=[-100.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=h0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, transient={0: True})
    ts = [(0.0, h0), (1000.0, h0 - dd)]
    if mech == "ghb":
        p = flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: [[(0, 0, 0), "h", 1.0e5]]})
    else:
        p = flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [[(0, 0, 0), "h"]]})
    p.ts.initialize(filename="h.ts", timeseries=ts, time_series_namerecord=["h"],
                    interpolation_methodrecord=["linearend"])
    kw = dict(opts or {})
    if head_based:
        kw["head_based"] = True
    pdat = [[0, (0, 0, 0), "nodelay", pcs0, 20.0, 1.0, 1e-3, 1e-5, 0.4, 0.0, 0.0]]
    flopy.mf6.ModflowGwfcsub(gwf, ninterbeds=1, cg_ske_cr=0.0, cg_theta=0.3, packagedata=pdat,
                             compaction_filerecord="c.cmp", **kw)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, out = sim.run_simulation(silent=True)
    assert ok, out[-10:]
    c = flopy.utils.HeadFile(os.path.join(ws, "c.cmp"), text="CSUB-COMPACTION")
    h = flopy.utils.HeadFile(os.path.join(ws, "gwf.hds"))
    return float(c.get_data(totim=c.get_times()[-1]).ravel()[0]), float(h.get_data(totim=h.get_times()[-1]).ravel()[0])
