"""MSP02 reference: regional pumping from a confined aquifer containing delay clay lenses (CSUB, head-based).
Answer: land subsidence (sum of interbed + coarse-grained compaction over all layers) after 10 years."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
FT = 0.3048
NROW = NCOL = 41
DX = 200.0
TOP = 100.0
BOTM = [60.0, 35.0, -15.0]
KH = [10.0, 0.005, 2.5]
KV = [1.0, 0.001, 0.3]
H0 = 92.0
Q_LPS = 85.0
SSV = 1.25e-4 / FT       # 1/ft -> 1/m
SSE = 4.0e-6 / FT
SSK_CG = 1.5e-6 / FT     # coarse-grained (sand) skeletal specific storage
N_LENS, B_LENS, KV_LENS = 6, 2.0, 2.0e-9 / 100.0 * 86400.0  # 2.0e-9 cm/s -> m/d
PC_BELOW = 7.0
YEARS = 10.0
OBS = {"well": (20, 20), "benchmark": (20, 23)}  # benchmark 600 m east of the well


def run(ws, nlens=N_LENS, blens=B_LENS, pcs0=-PC_BELOW, ssv=SSV, sse=SSE, sscg=SSK_CG,
        nper_steps=120, ndelaycells=19, sto_ss=0.0, cdelay="delay"):
    sim = flopy.mf6.MFSimulation(sim_name="msp02", sim_ws=ws, exe_name=MF6)
    tend = YEARS * 365.25
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (tend, nper_steps, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8, outer_maximum=500,
                         linear_acceleration="bicgstab")
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=NROW, ncol=NCOL, delr=DX, delc=DX, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfnpf(gwf, k=KH, k33=KV, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=sto_ss, steady_state={0: True}, transient={1: True})
    chd = []
    for k in (0, 2):
        for i in range(NROW):
            for j in range(NCOL):
                if i in (0, NROW - 1) or j in (0, NCOL - 1):
                    chd.append([(k, i, j), H0])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    q = Q_LPS * 86.4
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [[(2, 20, 20), -q]]})
    # CSUB: coarse-grained storage in all layers; delay clay lenses in every non-boundary layer-3 cell
    pdata = []
    ib = 0
    for i in range(1, NROW - 1):
        for j in range(1, NCOL - 1):
            pdata.append([ib, (2, i, j), cdelay, pcs0, blens, float(nlens), ssv, sse, 0.45, KV_LENS, 0.0])
            ib += 1
    obs = []
    for name, (i, j) in OBS.items():
        for k in range(3):
            obs.append((f"{name}_cg{k}", "coarse-compaction", (k, i, j)))
        obs.append((f"{name}_ib", "compaction-cell", (2, i, j)))
    flopy.mf6.ModflowGwfcsub(gwf, head_based=True, ndelaycells=ndelaycells, ninterbeds=len(pdata),
                             cg_ske_cr=sscg, cg_theta=0.30, packagedata=pdata,
                             compaction_filerecord="csub.cmp",
                             observations={"csub.obs.csv": obs})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    o = np.genfromtxt(os.path.join(ws, "csub.obs.csv"), delimiter=",", names=True)
    cmp_file = flopy.utils.HeadFile(os.path.join(ws, "csub.cmp"), text="CSUB-COMPACTION")
    c = cmp_file.get_data(totim=cmp_file.get_times()[-1])
    out = {}
    for name, (i, j) in OBS.items():
        out[f"subsidence_{name}_m"] = float(c[:, i, j].sum())
    h = gwf.output.head().get_data()
    out["_dd_l3_well"] = H0 - float(h[2, 20, 20])
    out["_dd_l3_bench"] = H0 - float(h[2, 20, 23])
    # cross-check: CSUB observations (coarse layers 1-2 + total cell compaction in layer 3)
    out["_obs_check_bench"] = float(o["BENCHMARK_CG0"][-1] + o["BENCHMARK_CG1"][-1] + o["BENCHMARK_IB"][-1])
    return out


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    print(ans)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=1)
