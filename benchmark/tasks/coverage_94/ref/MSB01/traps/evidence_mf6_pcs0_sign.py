"""Minimal evidence model for the mf6_behavior trap of MSB01 (MF6 6.8.1).

One confined cell (100 m thick) with a 20 m no-delay interbed (Sske 5e-6, Sskv 3e-4 1/m), head lowered by ~20 m with a
general-head boundary, HEAD_BASED formulation, coarse storage zero.  PCS0 without SPECIFIED_INITIAL_* is an offset from
the initial head: a NEGATIVE offset gives a preconsolidation head below the initial head (overconsolidated); a POSITIVE
offset puts the preconsolidation stress below the initial stress and MF6 silently resets it to the initial stress
(normally consolidated).  Expected printout (m of compaction):
    pcs0 = -8  -> 8*20*5e-6 + (19.8-8)*20*3e-4 = 0.0716
    pcs0 =  0  -> 19.8*20*3e-4               = 0.1188
    pcs0 = +8  -> 0.1188 (same as 0)
"""
import os, shutil, numpy as np, flopy, pandas as pd
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

def run(pcs0, tag):
    ws = os.path.join(HERE, "evid_" + tag)
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1000.0, 50, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-8, inner_dvclose=1e-9, outer_maximum=100)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="e")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=1.0, delc=1.0, top=-200.0, botm=-300.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, transient={0: True})
    ghb = flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: [((0, 0, 0), "hts", 1.0e5)]})
    ghb.ts.initialize(filename="e.ghb.ts", timeseries=[(0.0, 0.0), (1000.0, -20.0)], time_series_namerecord="hts",
                      interpolation_methodrecord="linear")
    pk = [(0, (0, 0, 0), "nodelay", pcs0, 20.0, 1.0, 3e-4, 5e-6, 0.4, 999.0, 999.0)]
    flopy.mf6.ModflowGwfcsub(gwf, head_based=True, ninterbeds=1, cg_ske_cr=0.0, cg_theta=0.3, packagedata=pk,
                             observations={"e.csub.csv": [("c", "compaction-cell", (0, 0, 0))]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="e.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    c = float(pd.read_csv(os.path.join(ws, "e.csub.csv"))["C"].iloc[-1])
    shutil.rmtree(ws)
    return c

if __name__ == "__main__":
    for p in (-8.0, 0.0, 8.0):
        print(f"HEAD_BASED relative pcs0 = {p:+.0f} m -> compaction {run(p, 'p%+d' % p):.5f} m")
