"""Minimal evidence model for the cumulative-output trap of XSB05 (MF6 6.8.1).

One cell (land surface 0 m, 100 m thick, effective-stress formulation with the default specific gravities, one 20 m
no-delay interbed).  Period 1 steady state, then two transient periods of 1000 d in which the head falls by 10 m each.
Printed: the `compaction-cell` observation at the end of every period.
  - the steady-state period reports no compaction;
  - the value at the end of period 3 is the total since the first transient step (periods 2 + 3), not the compaction of
    period 3 alone: the compaction of a later interval is a difference of two outputs.
"""
import os, shutil, flopy, pandas as pd
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

if __name__ == "__main__":
    ws = os.path.join(HERE, "evid_cum")
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=3, perioddata=[(1.0, 1, 1.0), (1000.0, 20, 1.0), (1000.0, 20, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-8, inner_dvclose=1e-9, outer_maximum=200)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="e")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=1.0, delc=1.0, top=0.0, botm=-100.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, steady_state={0: True}, transient={1: True})
    ghb = flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: [((0, 0, 0), "hts", 1.0e5)]})
    ghb.ts.initialize(filename="e.ts", timeseries=[(0.0, 0.0), (1.0, 0.0), (1001.0, -10.0), (2001.0, -20.0)], time_series_namerecord="hts",
                      interpolation_methodrecord="linearend")
    pk = [(0, (0, 0, 0), "nodelay", 0.0, 20.0, 1.0, 1.0e-4, 5.0e-6, 0.4, 999.0, 999.0)]
    flopy.mf6.ModflowGwfcsub(gwf, ninterbeds=1, cg_ske_cr=0.0, cg_theta=0.3, packagedata=pk, beta=0.0,
                             observations={"e.csub.csv": [("c", "compaction-cell", (0, 0, 0))]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="e.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    d = pd.read_csv(os.path.join(ws, "e.csub.csv"))
    shutil.rmtree(ws, ignore_errors=True)
    for t in (1.0, 1001.0, 2001.0):
        print(f"end of period at t = {t:6.0f} d: compaction-cell = {float(d.loc[(d['time'] - t).abs() < 1e-6, 'C'].iloc[0]):.5f} m")
