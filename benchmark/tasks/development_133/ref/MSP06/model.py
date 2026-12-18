"""MSP06 reference: shallow tile-drained model (50 m) stacked on a regional aquitard/aquifer model (100 m),
coupled VERTICALLY with a GWF-GWF exchange (ihc = 0, hwva = overlap area)."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NS, DS = 40, 50.0           # shallow: 40 x 40, 50 m, top 20 bottom 10
ND, DD = 20, 100.0          # deep: 20 x 20, 100 m; layer 1 aquitard 10 -> 4, layer 2 aquifer 4 -> -30
KS, KS_V = 4.0, 0.8
KAQT_V = 0.0008
KAQ = 25.0
RCH = 0.180 / 365.25
DRN_Z, DRN_LEAK = 18.8, 0.05      # tile drain elevation, drain leakance (1/d) per unit plan area
H_EDGE = 18.0
WELL_Q = 15.0                      # L/s
WELL = (750.0, 1250.0)             # x, y
OBS = (1150.0, 1050.0)             # deep-aquifer monitoring well


def run(ws, hwva=DS * DS, drn_cond=DRN_LEAK * DS * DS, cl2=3.0):
    sim = flopy.mf6.MFSimulation(sim_name="msp06", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-8, inner_dvclose=1e-10,
                         linear_acceleration="bicgstab", outer_maximum=300)
    s = flopy.mf6.ModflowGwf(sim, modelname="shallow", save_flows=True, newtonoptions="")
    flopy.mf6.ModflowGwfdis(s, nlay=1, nrow=NS, ncol=NS, delr=DS, delc=DS, top=20.0, botm=10.0)
    flopy.mf6.ModflowGwfnpf(s, k=KS, k33=KS_V, icelltype=1)
    flopy.mf6.ModflowGwfic(s, strt=18.0)
    flopy.mf6.ModflowGwfrcha(s, recharge=RCH)
    flopy.mf6.ModflowGwfdrn(s, stress_period_data=[[(0, i, j), DRN_Z, drn_cond] for i in range(NS) for j in range(NS)],
                            pname="tiles")
    flopy.mf6.ModflowGwfoc(s, head_filerecord="shallow.hds", budget_filerecord="shallow.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    d = flopy.mf6.ModflowGwf(sim, modelname="deep", save_flows=True, newtonoptions="")
    flopy.mf6.ModflowGwfdis(d, nlay=2, nrow=ND, ncol=ND, delr=DD, delc=DD, top=10.0, botm=[4.0, -30.0])
    flopy.mf6.ModflowGwfnpf(d, k=[0.02, KAQ], k33=[KAQT_V, KAQ / 10.0], icelltype=0)
    flopy.mf6.ModflowGwfic(d, strt=17.0)
    flopy.mf6.ModflowGwfchd(d, stress_period_data=[[(1, i, j), H_EDGE] for i in range(ND) for j in range(ND)
                                                   if i in (0, ND - 1) or j in (0, ND - 1)])
    wi, wj = int((2000.0 - WELL[1]) // DD), int(WELL[0] // DD)
    flopy.mf6.ModflowGwfwel(d, stress_period_data=[[(1, wi, wj), -WELL_Q * 86.4]])
    flopy.mf6.ModflowGwfoc(d, head_filerecord="deep.hds", saverecord=[("HEAD", "ALL")])
    exd = [[(0, i, j), (0, i // 2, j // 2), 0, 5.0, cl2, hwva] for i in range(NS) for j in range(NS)]
    flopy.mf6.ModflowGwfgwf(sim, exgmnamea="shallow", exgmnameb="deep", nexg=len(exd), exchangedata=exd)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    drn = s.output.budget().get_data(text="DRN")[0]
    hd = d.output.head().get_data()
    oi, oj = int((2000.0 - OBS[1]) // DD), int(OBS[0] // DD)
    return {"tile_drain_outflow_m3_per_d": float(-drn["q"].sum()), "head_deep_obs_m": float(hd[1, oi, oj])}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    print(ans)
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
