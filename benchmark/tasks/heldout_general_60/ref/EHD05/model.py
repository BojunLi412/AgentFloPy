"""EHD05 reference: delay-interbed consolidation (Terzaghi) after a step decline of aquifer head, CSUB
head-based formulation, SI units (m, days).

Aquifer = one active cell (500 m x 500 m, 40 m thick) whose head is forced through a GHB with a very
large conductance; first stress period steady (head 60 m), then the stage drops to 52 m.
Four identical delay interbeds, each 2.5 m thick (equivalent system: thick = 2.5 m, rnb = 4).
Writes answer.json.
"""
import json
import os

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
# model workspaces go outside the (quota-limited) project tree
import tempfile
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "EHD05")

H0, H1 = 60.0, 52.0
B_AQ = 40.0
NBED, BBED = 4, 2.5
KV = 4.0e-6          # m/d
SSV, SSE = 8.0e-4, 2.0e-5
THETA_CLAY = 0.45
CG_SKE = 4.0e-6
TOBS = (100.0, 365.0)
GAMMAW, BETA = 9806.65, 4.6512e-10


def run(ws, thick=BBED, rnb=float(NBED), ndelay=79, nstp=1460, tmult=1.0, tend=730.0, quiet=True):
    os.makedirs(ws, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="ehd05", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (tend, nstp, tmult)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-7, inner_dvclose=1e-9, outer_maximum=200)
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=500.0, delc=500.0, top=B_AQ, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=20.0, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, sy=0.0, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: [[(0, 0, 0), H0, 1.0e7]], 1: [[(0, 0, 0), H1, 1.0e7]]})
    pkg = [[0, (0, 0, 0), "delay", 0.0, thick, rnb, SSV, SSE, THETA_CLAY, KV, 0.0]]
    csub = flopy.mf6.ModflowGwfcsub(gwf, ninterbeds=1, head_based=True, ndelaycells=ndelay, cg_ske_cr=CG_SKE,
                                    cg_theta=0.30, packagedata=pkg, save_flows=True)
    csub.obs.initialize(filename="csub.obs", continuous={"csub_obs.csv": [("tcomp", "compaction-cell", (0, 0, 0)),
                                                                          ("ibcomp", "interbed-compaction", 1)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    d = np.genfromtxt(os.path.join(ws, "csub_obs.csv"), delimiter=",", names=True)
    t = d["time"] - 1.0
    return {to: float(np.interp(to, t, d["TCOMP"])) * 1000.0 for to in TOBS}  # mm


def terzaghi_U(tv, nterm=200):
    m = np.arange(nterm)
    M = np.pi / 2 * (2 * m + 1)
    return 1.0 - np.sum(2.0 / M**2 * np.exp(-M**2 * tv))


def analytic(t, thick=BBED, nbed=NBED):
    ssw = GAMMAW * BETA * THETA_CLAY          # water-compressibility storage in the clay
    cv = KV / (SSV + ssw)
    hd = thick / 2.0                           # drained top and bottom
    tv = cv * t / hd**2
    dh = H0 - H1
    ult_clay = SSV * thick * nbed * dh
    coarse = CG_SKE * (B_AQ - thick * nbed) * dh
    return (coarse + ult_clay * terzaghi_U(tv)) * 1000.0


if __name__ == "__main__":
    r = run(os.path.join(WSROOT, "ws"))
    ans = {"subsidence_100d_mm": round(r[100.0], 3), "subsidence_365d_mm": round(r[365.0], 3)}
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    print(ans)
    print("analytic", [analytic(t) for t in TOBS])
