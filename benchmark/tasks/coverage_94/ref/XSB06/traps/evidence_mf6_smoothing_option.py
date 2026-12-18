"""Minimal evidence model for the smoothing trap of HSB02 (MF6 6.8.1).

Three confined cells in a row; the head of the two end cells is lowered by 20 m in 2000 d (400 time steps of 50 d over
20000 d); the middle cell holds a delay-interbed system (2 beds of 10 m, Kv 1e-5, Sske 5e-6, Sskv 3e-4, preconsolidation
head 5 m below the start), HEAD_BASED.  Printed: compaction after 1000, 2000, 5000 and 20000 d and the initial
effective stress of the cell.  Ultimate value by hand: 20 x (5e-6 x 5 + 3e-4 x 15) = 0.0905 m.
 - deep cell (top -200 m): CSUB's bookkeeping stress is negative, the smoothing is switched off internally -> same result;
 - shallow cell (top +20 m): positive stress, smoothing active -> the ultimate compaction is 2 % low already with 0.5 m
   of head change per step; with the small increments per step of a slowly developing drawdown (HSB02: a few hundredths
   of a foot per step against a window of 0.1 % of several hundred feet) almost all inelastic compaction is lost
   (trap_8: -84 %).
"""
import os, shutil, flopy, pandas as pd
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

def run(tag, pcs0=-5.0, sig0=None, top=-200.0, **opt):
    ws = os.path.join(HERE, "evid_" + tag); shutil.rmtree(ws, ignore_errors=True)
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(20000.0, 400, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-6, inner_dvclose=1e-8, outer_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="e")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=3, delr=1.0, delc=1.0, top=top, botm=top - 100.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1000.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, transient={0: True})
    chd = flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((0, 0, 0), "h"), ((0, 0, 2), "h")]})
    chd.ts.initialize(filename="e.ts", timeseries=[(0.0, 0.0), (2000.0, -20.0), (20000.0, -20.0)], time_series_namerecord="h", interpolation_methodrecord="linear")
    pk = [(0, (0, 0, 1), "delay", pcs0, 10.0, 2.0, 3e-4, 5e-6, 0.4, 1e-5, 0.0)]
    spd = {0: [((0, 0, 1), sig0)]} if sig0 else None
    flopy.mf6.ModflowGwfcsub(gwf, ninterbeds=1, cg_ske_cr=0.0, cg_theta=0.3, packagedata=pk, beta=0.0, stress_period_data=spd, maxsig0=1 if sig0 else None,
                             observations={"e.csub.csv": [("c", "compaction-cell", (0, 0, 1)), ("es", "estress-cell", (0, 0, 1))]}, **opt)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="e.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok = sim.run_simulation(silent=True)[0]
    if not ok: return "FAILED"
    d = pd.read_csv(os.path.join(ws, "e.csub.csv"))
    shutil.rmtree(ws, ignore_errors=True)
    return [round(float(d["C"].iloc[i]), 5) for i in (19, 39, 99, 399)], round(float(d["ES"].iloc[0]), 2)
print("HB hard    ", run("a", head_based=True))
print("HB smooth  ", run("b", head_based=True, elastic_inelastic_smoothing=True))
print("HB hard shallow (top 0: positive stresses)  ", run("e", top=20.0, head_based=True))
print("HB smooth shallow ", run("f", top=20.0, head_based=True, elastic_inelastic_smoothing=True))
