"""Minimal evidence models for the mf6_behavior traps of XSB06 (MF6 6.8.1).

(1) PCS0 in the default effective-stress formulation.  One cell, land surface at 0 m, 100 m thick, head at land surface
    (initial effective stress at the cell bottom 100 m of water), head lowered by 20 m with a general-head boundary,
    compression indices Cc 0.3, Cr 0.03, void ratio 1.0, one no-delay bed of 20 m.
        PCS0 = +8  -> overconsolidated by 8 m of stress (less compaction)
        PCS0 =  0  -> normally consolidated
        PCS0 = -8  -> identical to 0: a negative offset is silently reset
(2) H0 of a delay bed with SPECIFIED_INITIAL_DELAY_HEAD: see evidence_mf6_delay_and_offsets.py in this folder, cases
    G0, G and H (H0 = +5 as an offset raises the starting head of the beds; with the SPECIFIED option H0 is ignored).
    In XSB06 itself: traps/trap_1_*.json is identical to a run without any excess pore pressure.
"""
import os, shutil, flopy, pandas as pd
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

def run(pcs0, tag):
    ws = os.path.join(HERE, "evid_" + tag)
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1000.0, 100, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-8, inner_dvclose=1e-9, outer_maximum=200)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="e")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=1.0, delc=1.0, top=0.0, botm=-100.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, transient={0: True})
    ghb = flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: [((0, 0, 0), "hts", 1.0e5)]})
    ghb.ts.initialize(filename="e.ts", timeseries=[(0.0, 0.0), (1000.0, -20.0)], time_series_namerecord="hts", interpolation_methodrecord="linearend")
    pk = [(0, (0, 0, 0), "nodelay", pcs0, 20.0, 1.0, 0.3, 0.03, 0.5, 999.0, 999.0)]
    flopy.mf6.ModflowGwfcsub(gwf, compression_indices=True, ninterbeds=1, cg_ske_cr=0.0, cg_theta=0.5, packagedata=pk, beta=0.0,
                             observations={"e.csub.csv": [("c", "compaction-cell", (0, 0, 0)), ("es", "estress-cell", (0, 0, 0))]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="e.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    d = pd.read_csv(os.path.join(ws, "e.csub.csv"))
    shutil.rmtree(ws, ignore_errors=True)
    return float(d["C"].iloc[-1]), float(d["ES"].iloc[0]), float(d["ES"].iloc[-1])

if __name__ == "__main__":
    for p in (8.0, 0.0, -8.0):
        c, e0, e1 = run(p, "p%+d" % p)
        print(f"effective-stress formulation, PCS0 = {p:+.0f} m -> compaction {c:.5f} m (effective stress at the cell bottom {e0:.1f} -> {e1:.1f} m)")
