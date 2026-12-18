"""Minimal evidence model for the mf6_behavior trap of HSB03 (MF6 6.8.1).

One confined cell (100 m thick, coarse Sske 1e-5 1/m) with a 20 m no-delay interbed (Sske 5e-6, Sskv 3e-4 1/m),
HEAD_BASED, normally consolidated.  The head is lowered linearly by 20 m in 1000 d (50 time steps), once with a
general-head boundary of large conductance and once with a constant-head (CHD) cell, both from the same time series.
Both runs end with the same head (-19.8 m: a LINEAR time series is applied as the time-step average, so the last step
sees the mean of -19.6 and -20.0), but:
    GHB: compaction = (80 x 1e-5 + 20 x 3e-4) x 19.8 = 0.13464 m
    CHD: compaction = 0  (CSUB skips coarse-grained and interbed terms where ibound < 1)
"""
import os, shutil, flopy, pandas as pd
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

def run(driver):
    ws = os.path.join(HERE, "evid_" + driver)
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1000.0, 50, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-8, inner_dvclose=1e-9, outer_maximum=100)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="e")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=1.0, delc=1.0, top=-200.0, botm=-300.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, transient={0: True})
    if driver == "ghb":
        p = flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: [((0, 0, 0), "hts", 1.0e5)]})
    else:
        p = flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((0, 0, 0), "hts")]})
    p.ts.initialize(filename="e.ts", timeseries=[(0.0, 0.0), (1000.0, -20.0)], time_series_namerecord="hts", interpolation_methodrecord="linear")
    pk = [(0, (0, 0, 0), "nodelay", 0.0, 20.0, 1.0, 3e-4, 5e-6, 0.4, 999.0, 999.0)]
    flopy.mf6.ModflowGwfcsub(gwf, head_based=True, ninterbeds=1, cg_ske_cr=1e-5, cg_theta=0.3, packagedata=pk, beta=0.0,
                             observations={"e.csub.csv": [("c", "compaction-cell", (0, 0, 0))]})
    flopy.mf6.ModflowUtlobs(gwf, continuous={"e.head.csv": [("h", "head", (0, 0, 0))]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="e.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    c = float(pd.read_csv(os.path.join(ws, "e.csub.csv"))["C"].iloc[-1]); h = float(pd.read_csv(os.path.join(ws, "e.head.csv"))["H"].iloc[-1])
    shutil.rmtree(ws, ignore_errors=True)
    return h, c

if __name__ == "__main__":
    for d in ("ghb", "chd"):
        h, c = run(d)
        print(f"{d.upper()}: final head {h:.3f} m, compaction {c:.5f} m")
