"""MHD04 reference: land subsidence from 20 years of pumping a deep confined aquifer below a clay
aquitard (GWF + CSUB, effective-stress formulation with compression indices).

Units: m, days.  6 model layers: (1) upper unconfined aquifer, (2-5) clay aquitard in four 5-m layers
(no-delay interbeds filling each cell), (6) deep aquifer with five 2-m delay interbeds per cell.
Writes answer.json.
"""
import json
import os
import sys
import tempfile

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "MHD04")

YR = 365.25
N, D = 41, 150.0
TOP = 100.0
BOTM = [60.0, 55.0, 50.0, 45.0, 40.0, 0.0]
H0 = 95.0
QW = 12000.0                       # m3/d (139 L/s)
WELL = (5, 20, 20)
OBS = (20, 30)                     # 1500 m east of the well
SGM, SGS = 1.85, 2.10
# coarse-grained (recompression index, porosity)
CG_CR = [0.003, 0.0, 0.0, 0.0, 0.0, 0.004]
CG_TH = [0.30, 0.45, 0.45, 0.45, 0.45, 0.32]
# aquitard no-delay interbeds (fill each 5-m cell)
AQT = dict(cc=0.30, cr=0.03, theta=0.45)
# deep-aquifer delay interbeds: five beds 2 m thick per cell
DLY = dict(nbed=5, b=2.0, cc=0.25, cr=0.025, theta=0.42, kv=3.0e-7)
H_PC = 88.0                        # preconsolidation head (lowest historical level), absolute m
PCS_OFF = H0 - H_PC                # 7 m of water above the initial effective stress


def run(ws, nstp=240, years=20.0, sgm=SGM, sgs=SGS, dly_thick=DLY["b"], dly_rnb=float(DLY["nbed"]),
        pcs0=PCS_OFF, pcs_opts=None, ndelay=19, quiet=True):
    os.makedirs(ws, exist_ok=True)
    nlay = len(BOTM)
    sim = flopy.mf6.MFSimulation(sim_name="mhd04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (years * YR, nstp, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-5, inner_dvclose=1e-7,
                               outer_maximum=300, linear_acceleration="BICGSTAB", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=N, ncol=N, delr=D, delc=D, top=TOP, botm=BOTM)
    xc = (np.arange(N) + 0.5) * D
    kdeep = np.where(xc[None, :] < 2400.0, 12.0, 30.0) * np.ones((N, 1))   # finer sand west of x = 2400 m
    k = np.zeros((nlay, N, N))
    k33 = np.zeros((nlay, N, N))
    k[0], k33[0] = 15.0, 1.5
    for i in range(1, 5):
        k[i], k33[i] = 0.01, 2.0e-4
    k[5], k33[5] = kdeep, kdeep / 10.0
    flopy.mf6.ModflowGwfnpf(gwf, k=k, k33=k33, icelltype=[1, 0, 0, 0, 0, 0], save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0, 0, 0, 0], ss=0.0, sy=[0.20, 0, 0, 0, 0, 0],
                            steady_state={0: True}, transient={1: True})
    chd = [[(0, r, c), H0] for r in range(N) for c in range(N) if r in (0, N - 1) or c in (0, N - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [[WELL, -QW]]}, pname="WEL")
    # CSUB
    pkd = []
    ib = 0
    for lay in range(1, 5):
        for r in range(N):
            for c in range(N):
                pkd.append([ib, (lay, r, c), "nodelay", pcs0, 1.0, 1.0, AQT["cc"], AQT["cr"], AQT["theta"], 0.0, 0.0])
                ib += 1
    for r in range(N):
        for c in range(N):
            pkd.append([ib, (5, r, c), "delay", pcs0, dly_thick, dly_rnb, DLY["cc"], DLY["cr"], DLY["theta"],
                        DLY["kv"], 0.0])
            ib += 1
    opts = dict(compression_indices=True, cell_fraction=True, ndelaycells=ndelay, save_flows=True,
                zdisplacement_filerecord="csub.zdis", boundnames=False)
    if pcs_opts:
        opts.update(pcs_opts)
    # thick_frac: aquitard interbeds are a cell fraction (1.0); delay beds need a fraction too
    for p in pkd:
        if p[2] == "delay":
            p[4] = p[4] / (BOTM[4] - BOTM[5])
    cg_cr = np.array([np.full((N, N), v) for v in CG_CR])
    cg_th = np.array([np.full((N, N), v) for v in CG_TH])
    csub = flopy.mf6.ModflowGwfcsub(gwf, ninterbeds=len(pkd), cg_ske_cr=cg_cr, cg_theta=cg_th, sgm=sgm, sgs=sgs,
                                    packagedata=pkd, **opts)
    obsl = [("sub_well", "compaction-cell", (lay, WELL[1], WELL[2])) for lay in range(nlay)]
    obsl += [("sub_obs", "compaction-cell", (lay, OBS[0], OBS[1])) for lay in range(nlay)]
    csub.obs.initialize(filename="csub.obs", continuous={"csub_obs.csv": [(f"{n}_{i % nlay}", t, c) for i, (n, t, c) in enumerate(obsl)]})
    flopy.mf6.ModflowUtlobs(gwf, continuous={"head_obs.csv": [("hw", "HEAD", WELL), ("ho", "HEAD", (5, OBS[0], OBS[1])),
                                                               ("hw1", "HEAD", (0, WELL[1], WELL[2]))]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    d = np.genfromtxt(os.path.join(ws, "csub_obs.csv"), delimiter=",", names=True)
    h = np.genfromtxt(os.path.join(ws, "head_obs.csv"), delimiter=",", names=True)
    sw = sum(d[f"SUB_WELL_{i}"][-1] for i in range(nlay))
    so = sum(d[f"SUB_OBS_{i}"][-1] for i in range(nlay))
    zd = flopy.utils.HeadFile(os.path.join(ws, "csub.zdis"), text="CSUB-ZDISPLACE").get_data()
    return {"subsidence_well_20yr_cm": float(sw * 100.0), "subsidence_obs_20yr_cm": float(so * 100.0),
            "zdisp_top_well_cm": float(zd[0, WELL[1], WELL[2]] * 100.0),
            "deep_layer_comp_well_cm": float(d["SUB_WELL_5"][-1] * 100.0),
            "head_well_cell": float(h["HW"][-1]), "head_obs_deep": float(h["HO"][-1]), "head_upper_at_well": float(h["HW1"][-1])}


if __name__ == "__main__":
    r = run(os.path.join(WSROOT, "ws"))
    json.dump({"subsidence_well_20yr_cm": round(r["subsidence_well_20yr_cm"], 3),
               "subsidence_obs_20yr_cm": round(r["subsidence_obs_20yr_cm"], 3)},
              open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    json.dump(r, open(os.path.join(HERE, "run_details.json"), "w"), indent=2)
    print(r)
