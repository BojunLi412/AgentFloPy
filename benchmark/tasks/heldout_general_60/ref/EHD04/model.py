"""EHD04 reference: no-delay interbed + coarse-grained compaction under a prescribed aquifer-head history,
CSUB head-based formulation, US customary units (ft, days).

Aquifer = one active cell (1000 ft x 1000 ft, 100 ft thick) whose head is forced through a GHB
(conductance 1e6 ft2/d) whose stage follows the stated head record (linear time series).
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
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "EHD04")

YR = 365.25
H0 = 250.0
# head record (time in years, head ft)
RECORD = [(0.0, 250.0), (10.0, 150.0), (12.0, 150.0), (15.0, 190.0), (20.0, 190.0)]
B_AQ = 100.0
B_CLAY = 30.0
CG_SKE = 2.0e-6     # 1/ft
SSE_CLAY = 1.5e-5   # 1/ft
SSV_CLAY = 4.0e-4   # 1/ft
PCS_PSI = 13.0
GAMMAW = 62.4       # lb/ft3
PCS_FT = PCS_PSI * 144.0 / GAMMAW   # 30.0 ft of water


def run(ws, pcs0=-PCS_FT, nstep_per_yr=12, quiet=True, extra_opts=None):
    os.makedirs(ws, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="ehd04", sim_ws=ws, exe_name=MF6)
    # SP1 steady (pre-development), then 4 transient periods matching the record segments
    seg = [(RECORD[i + 1][0] - RECORD[i][0]) for i in range(len(RECORD) - 1)]
    pd = [(1.0, 1, 1.0)] + [(s * YR, max(1, int(round(s * nstep_per_yr))), 1.0) for s in seg]
    flopy.mf6.ModflowTdis(sim, nper=len(pd), perioddata=pd, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="")
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-6, inner_dvclose=1e-8)
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=1000.0, delc=1000.0, top=B_AQ, botm=0.0, length_units="feet")
    flopy.mf6.ModflowGwfnpf(gwf, k=50.0, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, sy=0.0, steady_state={0: True}, transient={1: True})
    # GHB stage time series (time measured from the start of the simulation; SP1 lasts 1 day)
    ts = [(0.0, H0)] + [(1.0 + t * YR, h) for t, h in RECORD]
    ghb = flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: [[(0, 0, 0), "stage", 1.0e6]]}, pname="GHB")
    ghb.ts.initialize(filename="stage.ts", timeseries=ts, time_series_namerecord="stage", interpolation_methodrecord="linearend")
    opts = dict(head_based=True, save_flows=True, gammaw=GAMMAW, beta=2.227e-8)
    if extra_opts:
        opts.update(extra_opts)
    pkg = [[0, (0, 0, 0), "nodelay", pcs0, B_CLAY, 1.0, SSV_CLAY, SSE_CLAY, 0.40, 0.0, 0.0]]
    csub = flopy.mf6.ModflowGwfcsub(gwf, ninterbeds=1, cg_ske_cr=CG_SKE, cg_theta=0.30, packagedata=pkg, **opts)
    csub.obs.initialize(filename="csub.obs", continuous={"csub_obs.csv": [("tcomp", "compaction-cell", (0, 0, 0)),
                                                                          ("ibcomp", "interbed-compaction", 1),
                                                                          ("head", "estress-cell", (0, 0, 0))]})
    gobs = flopy.mf6.ModflowUtlobs(gwf, continuous={"head_obs.csv": [("h", "HEAD", (0, 0, 0))]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    d = np.genfromtxt(os.path.join(ws, "csub_obs.csv"), delimiter=",", names=True)
    h = np.genfromtxt(os.path.join(ws, "head_obs.csv"), delimiter=",", names=True)
    t_yr = (d["time"] - 1.0) / YR

    def at(yr):
        i = np.argmin(abs(t_yr - yr))
        return float(d["TCOMP"][i]), float(h["H"][i])

    return {"yr12": at(12.0), "yr20": at(20.0)}


def analytic():
    b_cg = B_AQ - B_CLAY
    dh1 = 100.0
    comp12 = CG_SKE * b_cg * dh1 + B_CLAY * (SSE_CLAY * PCS_FT + SSV_CLAY * (dh1 - PCS_FT))
    comp20 = comp12 - (CG_SKE * b_cg + SSE_CLAY * B_CLAY) * 40.0
    return comp12, comp20


if __name__ == "__main__":
    r = run(os.path.join(WSROOT, "ws"))
    ans = {"subsidence_yr12_ft": round(r["yr12"][0], 5), "subsidence_yr20_ft": round(r["yr20"][0], 5)}
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    print(ans, "heads", r["yr12"][1], r["yr20"][1])
    print("analytic", analytic())
