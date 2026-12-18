"""Minimal evidence model for trap 8 of XSB05 (MF6 6.8.1): period data stay in force until the next PERIOD block.

Confined strip of 11 cells with a constant head at one end, three steady stress periods, array recharge.
PERIOD 1: recharge 1e-3; PERIOD 2: recharge 3e-4; no block for period 3.
Printed: total recharge of each period from the budget.  Period 3 repeats period 2 (it does not go back to period 1),
so a factor applied for some years has to be written back explicitly in the first year after them.
"""
import os, shutil, flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

if __name__ == "__main__":
    ws = os.path.join(HERE, "evid_persist")
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=3, perioddata=[(1.0, 1, 1.0)] * 3)
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="e", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=11, delr=100.0, delc=100.0, top=50.0, botm=-50.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((0, 0, 0), 10.0)]})
    flopy.mf6.ModflowGwfrcha(gwf, recharge={0: 1.0e-3, 1: 3.0e-4})
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="e.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "e.cbc"))
    for p in range(3):
        q = sum(float(rec["q"].sum()) for rec in cbc.get_data(text="RCH", kstpkper=(0, p)))
        print(f"period {p + 1}: total recharge {q:.1f}")
    cbc.close(); shutil.rmtree(ws, ignore_errors=True)
