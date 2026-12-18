"""ESP03 reference: two GWF models joined by a GWF-GWF exchange (1 coarse cell : 2 fine cells across the seam)."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
# model A (upland terrace): 12 columns x 100 m, one row 200 m wide, top 50, bottom 20, K 15 m/d
# model B (floodplain):      6 columns x 50 m, two rows 100 m wide, top 50, bottom 25, K 4 m/d
KA, KB, HA0, HB_END = 15.0, 4.0, 48.0, 41.0


def run(ws, hwva=100.0, cl1=50.0, cl2=25.0):
    sim = flopy.mf6.MFSimulation(sim_name="esp03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-10, inner_dvclose=1e-12)
    a = flopy.mf6.ModflowGwf(sim, modelname="terrace", save_flows=True)
    flopy.mf6.ModflowGwfdis(a, nlay=1, nrow=1, ncol=12, delr=100.0, delc=200.0, top=50.0, botm=20.0)
    flopy.mf6.ModflowGwfnpf(a, k=KA, icelltype=0)
    flopy.mf6.ModflowGwfic(a, strt=45.0)
    flopy.mf6.ModflowGwfchd(a, stress_period_data=[[(0, 0, 0), HA0]])
    flopy.mf6.ModflowGwfoc(a, head_filerecord="terrace.hds", saverecord=[("HEAD", "ALL")])
    b = flopy.mf6.ModflowGwf(sim, modelname="flood", save_flows=True)
    flopy.mf6.ModflowGwfdis(b, nlay=1, nrow=2, ncol=6, delr=50.0, delc=100.0, top=50.0, botm=25.0)
    flopy.mf6.ModflowGwfnpf(b, k=KB, icelltype=0)
    flopy.mf6.ModflowGwfic(b, strt=45.0)
    flopy.mf6.ModflowGwfchd(b, stress_period_data=[[(0, 0, 5), HB_END], [(0, 1, 5), HB_END]])
    flopy.mf6.ModflowGwfoc(b, head_filerecord="flood.hds", saverecord=[("HEAD", "ALL")])
    exd = [[(0, 0, 11), (0, r, 0), 1, cl1, cl2, hwva] for r in range(2)]
    flopy.mf6.ModflowGwfgwf(sim, exgmnamea="terrace", exgmnameb="flood", nexg=2, exchangedata=exd,
                            save_flows=True, print_flows=True)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    ha = a.output.head().get_data()[0, 0, :]
    # exchange flow = flow out of B's CHD cells (steady state, no other stresses)
    hb = b.output.head().get_data()[0]
    q = KB * 25.0 * 100.0 * (hb[:, 4] - hb[:, 5]).sum() / 50.0
    return {"seam_flow_m3_per_d": float(q), "head_terrace_last_cell_m": float(ha[-1])}


def closed_form():
    w = 200.0
    ra = (11 * 100.0 + 50.0) / (KA * 30.0 * w)
    rb = (25.0 + 5 * 50.0) / (KB * 25.0 * w)
    q = (HA0 - HB_END) / (ra + rb)
    h_last = HA0 - q * 1100.0 / (KA * 30.0 * w)
    return q, h_last


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans, "closed form", closed_form())
    trap = run(os.path.join(here, "traps", "hwva200"), hwva=200.0)
    print("trap hwva=200:", trap)
    json.dump({"hwva200": trap}, open(os.path.join(here, "traps", "results.json"), "w"), indent=1)
