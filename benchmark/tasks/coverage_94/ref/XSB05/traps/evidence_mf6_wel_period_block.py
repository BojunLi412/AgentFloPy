"""Minimal evidence model for the WEL trap of XSB04 and XSB05 (MF6 6.8.1): a new PERIOD block replaces the whole list.

Confined strip of 11 cells with a constant head at one end, two stress periods (both steady).
 A: one WEL package, PERIOD 1 = old well (-100), PERIOD 2 = new well only (-50)      -> the old well stops in period 2
 B: one WEL package, PERIOD 1 = old well, PERIOD 2 = old well and new well
 C: old well in one WEL package (PERIOD 1 only), new well in a second WEL package from PERIOD 2 -> same as B
Printed: total well discharge of period 2 from the budget.
"""
import os, shutil, flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

def run(tag):
    ws = os.path.join(HERE, "evid_" + tag)
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="e", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=11, delr=100.0, delc=100.0, top=0.0, botm=-50.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((0, 0, 0), 10.0)]})
    old, new = ((0, 0, 5), -100.0), ((0, 0, 8), -50.0)
    if tag == "A":
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [old], 1: [new]})
    elif tag == "B":
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [old], 1: [old, new]})
    else:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [old]})
        flopy.mf6.ModflowGwfwel(gwf, pname="wel_new", filename="e.wel_new", stress_period_data={1: [new]})
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="e.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "e.cbc"))
    q = sum(float(rec["q"].sum()) for rec in cbc.get_data(text="WEL", kstpkper=(0, 1)))
    cbc.close(); shutil.rmtree(ws, ignore_errors=True)
    return q

if __name__ == "__main__":
    for tag in "ABC":
        print(tag, "well discharge in period 2:", run(tag))
