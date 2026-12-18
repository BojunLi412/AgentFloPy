"""Minimal evidence models for the mf6_behavior traps of HSB02 (MF6 6.8.1).

Three confined cells in a row (100 ft thick, K 1000), constant heads 20 ft below the starting head in the two end cells,
HEAD_BASED, coarse storage zero, in the middle cell one delay-interbed system (Kv 1e-6, Sske 5e-6, Sskv 3e-4).  Printed: compaction after 1000 d and 20000 d.

 A  THICK 10, RNB 2            -> system of 20 ft made of two 10-ft beds (fast: drainage path 5 ft)
 B  THICK 20, RNB 1            -> one 20-ft bed (slow: drainage path 10 ft)             => THICK is ONE bed
 C  THICK 20, RNB 2            -> 40 ft of clay: twice the ultimate compaction of B   => system thickness = THICK x RNB
 D  CELL_FRACTION, 0.10, RNB 2 -> identical to A                                         => the fraction is one bed too
 E  20 ft no-delay bed, PCS0 = 0  -> 20 x 3e-4 x 20 = 0.1200 ft
 E2 same, PCS0 = -8            -> preconsolidation head 8 ft below the start: 20 x (5e-6 x 8 + 3e-4 x 12) = 0.0728 ft
 F  same, PCS0 = +8            -> identical to E: the positive offset is silently reset (normally consolidated)
 G0 as A with PCS0 = -100      -> purely elastic beds: 20 x 5e-6 x 20 = 0.0020 ft
 G  as G0 with H0 = +5         -> beds start 5 ft above the aquifer head (H0 is an offset): 20 x 5e-6 x 25 = 0.0025 ft
 H  as G plus SPECIFIED_INITIAL_DELAY_HEAD -> identical to G0: H0 is ignored, the beds start at the cell head
(G0, G, H use purely elastic beds because a bed that starts above the aquifer head and crosses its preconsolidation
 stress inside one large time step makes the hard elastic/inelastic switch of the delay solution oscillate.)
"""
import os, shutil, flopy, pandas as pd
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

def run(tag, thick=10.0, rnb=2.0, pcs0=0.0, h0=0.0, cdelay="delay", **opt):
    ws = os.path.join(HERE, "evid_" + tag)
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(20000.0, 200, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-6, inner_dvclose=1e-8, outer_maximum=500, print_option="summary")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="e")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=3, delr=1.0, delc=1.0, top=-200.0, botm=-300.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1000.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, transient={0: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((0, 0, 0), -20.0), ((0, 0, 2), -20.0)]})
    pk = [(0, (0, 0, 1), cdelay, pcs0, thick, rnb, 3e-4, 5e-6, 0.4, 1e-6, h0)]
    flopy.mf6.ModflowGwfcsub(gwf, head_based=True, ninterbeds=1, cg_ske_cr=0.0, cg_theta=0.3, packagedata=pk, beta=0.0,
                             observations={"e.csub.csv": [("c", "compaction-cell", (0, 0, 1))]}, **opt)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="e.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    d = pd.read_csv(os.path.join(ws, "e.csub.csv"))
    shutil.rmtree(ws, ignore_errors=True)
    return float(d["C"].iloc[9]), float(d["C"].iloc[-1])

if __name__ == "__main__":
    for tag, kw in [("A", {}), ("B", dict(thick=20.0, rnb=1.0)), ("C", dict(thick=20.0, rnb=2.0)), ("D", dict(thick=0.10, cell_fraction=True)),
                    ("E", dict(thick=20.0, rnb=1.0, cdelay="nodelay")), ("E2", dict(thick=20.0, rnb=1.0, cdelay="nodelay", pcs0=-8.0)),
                    ("F", dict(thick=20.0, rnb=1.0, cdelay="nodelay", pcs0=8.0)), ("G0", dict(pcs0=-100.0)), ("G", dict(pcs0=-100.0, h0=5.0)), ("H", dict(pcs0=-100.0, h0=5.0, specified_initial_delay_head=True))]:
        a, b = run(tag, **kw)
        print(f"{tag:2s}: compaction at 1000 d = {a:.5f} ft, at 20000 d = {b:.5f} ft")
