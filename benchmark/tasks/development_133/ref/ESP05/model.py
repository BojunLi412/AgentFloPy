"""ESP05 reference: grout curtain installed part-way through a run (TVK changes K of the curtain cells)."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
K_AQ = 8.0                    # m/d
K_GROUT_CM_S = 2.0e-5         # cm/s
K_GROUT = K_GROUT_CM_S / 100 * 86400.0   # m/d
BTH, DX, NCOL = 35.0, 10.0, 91           # cell centres 0..900 m
H_UP, H_DN = 62.0, 40.0
CURTAIN = (40, 41, 42)        # cells centred 400, 410, 420 m -> curtain occupies x = 395..425 m
X_OBS = 300.0


def run(ws, k_grout=K_GROUT):
    sim = flopy.mf6.MFSimulation(sim_name="esp05", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=3, perioddata=[(1.0, 1, 1.0), (99.0, 20, 1.0), (265.0, 53, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-9, inner_dvclose=1e-11)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=NCOL, delr=DX, delc=1.0, top=45.0, botm=10.0)
    npf = flopy.mf6.ModflowGwfnpf(gwf, k=K_AQ, icelltype=0, save_flows=True)
    flopy.mf6.ModflowUtltvk(npf, perioddata={2: [[(0, 0, c), "K", k_grout] for c in CURTAIN]})
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1.0e-5, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), H_UP], [(0, 0, NCOL - 1), H_DN]], save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    cbc = gwf.output.budget()
    hds = gwf.output.head()
    times = cbc.get_times()
    def seep(t):
        c = cbc.get_data(text="CHD", totim=t)[0]
        return float(c["q"][c["q"] > 0].sum())
    h = hds.get_data(totim=365.0)[0, 0, int(X_OBS / DX)]
    return {"seepage_before_m3_per_d_per_m": seep(100.0), "seepage_day365_m3_per_d_per_m": seep(365.0),
            "head_x300_day365_m": float(h)}


def closed_form():
    q0 = K_AQ * BTH * (H_UP - H_DN) / ((NCOL - 1) * DX)
    # resistance per unit width: curtain cells 395..425 (30 m) at K_GROUT, rest at K_AQ (cell-centred harmonic = exact)
    r = (900.0 - 30.0) / (K_AQ * BTH) + 30.0 / (K_GROUT * BTH)
    q1 = (H_UP - H_DN) / r
    h300 = H_UP - q1 * 300.0 / (K_AQ * BTH)
    return q0, q1, h300


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans, "closed form", closed_form())
    trap = run(os.path.join(here, "traps", "grout_k_as_m_per_s"), k_grout=K_GROUT_CM_S / 100 * 86400 * 100)
    print("trap (cm/s taken as m/s->x100):", trap)
    json.dump({"grout_k_as_m_per_s": trap, "closed_form": closed_form()}, open(os.path.join(here, "traps", "results.json"), "w"), indent=1)
