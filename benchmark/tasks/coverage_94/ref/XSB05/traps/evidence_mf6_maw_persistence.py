"""Minimal evidence model for the MAW trap of XSB05 (MF6 6.8.1): settings of an advanced package persist.

Confined 1 x 1 x 21 strip with a constant head at one end and two multi-aquifer wells, three steady stress periods.
PERIOD 1 sets RATE -100 for both wells.
 A: PERIOD 2 lists only well 2 (well 1 "deleted" from the block)   -> well 1 keeps pumping -100
 B: PERIOD 2 sets well 1 to RATE 0                                 -> well 1 stops
Printed: MAW rate of well 1 in period 2 (MAW observation).  (A WEL package would stop a well that is left out.)
"""
import os, shutil, flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

def run(tag):
    ws = os.path.join(HERE, "evid_" + tag)
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-8, inner_dvclose=1e-9)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="e", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=21, delr=100.0, delc=100.0, top=0.0, botm=-50.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((0, 0, 0), 10.0)]})
    pkd = [(0, 0.5, -50.0, 10.0, "THIEM", 1), (1, 0.5, -50.0, 10.0, "THIEM", 1)]
    cnd = [(0, 0, (0, 0, 8), 0.0, -50.0, 0.0, 0.0), (1, 0, (0, 0, 15), 0.0, -50.0, 0.0, 0.0)]
    per = {0: [(0, "rate", -100.0), (1, "rate", -100.0)]}
    per[1] = [(1, "rate", -100.0)] if tag == "A" else [(0, "rate", 0.0), (1, "rate", -100.0)]
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=2, packagedata=pkd, connectiondata=cnd, perioddata=per, observations={"e.maw.csv": [("q1", "rate", (0,))]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="e.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    import pandas as pd
    q = float(pd.read_csv(os.path.join(ws, "e.maw.csv"))["Q1"].iloc[-1])
    shutil.rmtree(ws, ignore_errors=True)
    return q

if __name__ == "__main__":
    for tag in "AB":
        print(tag, "rate of well 1 in period 2:", run(tag))
