"""ESP02 reference: no-delay clay interbeds (CSUB, head-based) under a permanent 30 m head decline."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
H0, HF = 40.0, 10.0          # initial and final head, m
B_IB = 9.0                   # total clay interbed thickness, m
SSE, SSV = 1.2e-5, 3.0e-4    # 1/m
PC_BELOW = 12.0              # preconsolidation head is 12 m below the initial head


def run(ws, pcs0=-PC_BELOW, nstp=120):
    sim = flopy.mf6.MFSimulation(sim_name="esp02", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (3650.0, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-8, inner_dvclose=1e-10)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=3, delr=100.0, delc=100.0, top=0.0, botm=-60.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, sy=0.0, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [[(0, 0, 0), H0], [(0, 0, 2), H0]],
                                                    1: [[(0, 0, 0), HF], [(0, 0, 2), HF]]})
    flopy.mf6.ModflowGwfcsub(gwf, head_based=True, ninterbeds=1, cg_ske_cr=1.0e-6, cg_theta=0.3,
                             packagedata=[(0, (0, 0, 1), "nodelay", pcs0, B_IB, 1.0, SSV, SSE, 0.4, 0.0, 0.0)],
                             compaction_interbed_filerecord="ib.cmp",
                             observations={"csub.obs.csv": [("ibc", "interbed-compaction", (0, 0, 1))]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    obs = np.genfromtxt(os.path.join(ws, "csub.obs.csv"), delimiter=",", names=True)
    return {"interbed_compaction_m": float(obs["IBC"][-1])}


def closed_form():
    hp = H0 - PC_BELOW
    return B_IB * (SSE * (H0 - hp) + SSV * (hp - HF))


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans, "closed form", closed_form())
    trap = run(os.path.join(here, "traps", "pcs0_positive"), pcs0=+PC_BELOW)
    print("trap pcs0=+12:", trap)
    json.dump({"pcs0_positive": trap, "closed_form": closed_form()}, open(os.path.join(here, "traps", "results.json"), "w"), indent=1)
