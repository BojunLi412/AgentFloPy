"""HHD03 reference: maximum municipal pumping rate (gpm) that keeps land subsidence at a historic building
(2,000 ft from the well) <= 0.50 ft after 30 years.  GWF + CSUB (effective-stress formulation with
compression indices), US customary units (ft, days).  Bisection on the pumping rate.

Layers: (1) unconfined sand 500->350 ft, (2-3) clay aquitard 350->300 ft in two 25-ft layers (no-delay
interbeds filling each cell), (4) deep confined aquifer 300->0 ft with eight 6-ft delay clay lenses per cell.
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
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "HHD03")

YR = 365.25
N, D = 31, 400.0               # 31 x 31 cells of 400 ft
TOP = 500.0
BOTM = [350.0, 325.0, 300.0, 0.0]
H0 = 480.0                     # pre-development head everywhere (ft)
WELL_RC = (15, 15)
BLDG_RC = (15, 20)             # 2,000 ft east of the well
YEARS = 30.0
LIMIT_FT = 0.50
GPM_TO_FT3D = 0.13368055555 * 1440.0     # 1 US gal = 0.133680556 ft3
GAMMAW = 62.4                  # lb/ft3
BETA = 3.2e-6 / 144.0          # 3.2e-6 1/psi -> ft2/lb
UW_MOIST, UW_SAT = 105.0, 137.0          # unit weights lb/ft3
PSI_TO_FT = 144.0 / GAMMAW
PC_PSI = 9.0                   # preconsolidation stress exceeds initial effective stress by 9 psi
NLENS, BLENS = 8, 6.0          # eight 6-ft clay lenses per deep-aquifer cell
DLY = dict(cc=0.22, cr=0.022, theta=0.40, kv=1.5e-6)   # kv ft/d
AQT = dict(cc=0.32, cr=0.032, theta=0.45)
CG_CR = [0.004, 0.0, 0.0, 0.005]
CG_TH = [0.32, 0.45, 0.45, 0.33]


def run(ws, q_gpm, nstp=180, sg=(UW_MOIST / GAMMAW, UW_SAT / GAMMAW), pcs0=PC_PSI * PSI_TO_FT,
        lens=(BLENS, float(NLENS)), gpm_factor=GPM_TO_FT3D, quiet=True):
    os.makedirs(ws, exist_ok=True)
    nlay = len(BOTM)
    sim = flopy.mf6.MFSimulation(sim_name="hhd03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (YEARS * YR, nstp, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-4, inner_dvclose=1e-6,
                               outer_maximum=300, linear_acceleration="BICGSTAB", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=N, ncol=N, delr=D, delc=D, top=TOP, botm=BOTM, length_units="feet")
    k = np.array([40.0, 0.05, 0.05, 25.0])
    k33 = np.array([4.0, 0.002, 0.002, 2.5])
    flopy.mf6.ModflowGwfnpf(gwf, k=list(k), k33=list(k33), icelltype=[1, 0, 0, 0])
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0, 0], ss=0.0, sy=[0.18, 0, 0, 0],
                            steady_state={0: True}, transient={1: True})
    chd = [[(0, r, c), H0] for r in range(N) for c in range(N) if r in (0, N - 1) or c in (0, N - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [[(3, *WELL_RC), -q_gpm * gpm_factor]]}, pname="WEL")
    pkd, ib = [], 0
    for lay in (1, 2):
        for r in range(N):
            for c in range(N):
                pkd.append([ib, (lay, r, c), "nodelay", pcs0, 1.0, 1.0, AQT["cc"], AQT["cr"], AQT["theta"], 0.0, 0.0])
                ib += 1
    for r in range(N):
        for c in range(N):
            pkd.append([ib, (3, r, c), "delay", pcs0, lens[0] / (BOTM[2] - BOTM[3]), lens[1], DLY["cc"], DLY["cr"],
                        DLY["theta"], DLY["kv"], 0.0])
            ib += 1
    csub = flopy.mf6.ModflowGwfcsub(gwf, ninterbeds=len(pkd), compression_indices=True, cell_fraction=True,
                                    gammaw=GAMMAW, beta=BETA, ndelaycells=19,
                                    cg_ske_cr=[np.full((N, N), v) for v in CG_CR],
                                    cg_theta=[np.full((N, N), v) for v in CG_TH],
                                    sgm=sg[0], sgs=sg[1], packagedata=pkd)
    obs = [(f"bl{l}", "compaction-cell", (l, *BLDG_RC)) for l in range(nlay)]
    obs += [(f"wl{l}", "compaction-cell", (l, *WELL_RC)) for l in range(nlay)]
    csub.obs.initialize(filename="csub.obs", continuous={"csub_obs.csv": obs})
    flopy.mf6.ModflowUtlobs(gwf, continuous={"head_obs.csv": [("hw", "HEAD", (3, *WELL_RC)), ("hb", "HEAD", (3, *BLDG_RC))]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    d = np.genfromtxt(os.path.join(ws, "csub_obs.csv"), delimiter=",", names=True)
    h = np.genfromtxt(os.path.join(ws, "head_obs.csv"), delimiter=",", names=True)
    sb = float(sum(d[f"BL{l}"][-1] for l in range(nlay)))
    sw = float(sum(d[f"WL{l}"][-1] for l in range(nlay)))
    return {"sub_bldg_ft": sb, "sub_well_ft": sw, "sub_bldg_deep_only_ft": float(d["BL3"][-1]),
            "head_well": float(h["HW"][-1]), "head_bldg": float(h["HB"][-1])}


def solve(tag, metric="sub_bldg_ft", lo=300.0, hi=3000.0, rtol=2e-4, **kw):
    """Find q (gpm) with metric(q) = LIMIT_FT; expands hi if needed."""
    hist = []

    def f(q):
        r = run(os.path.join(WSROOT, tag), q, **kw)
        hist.append((q, r))
        return r[metric] - LIMIT_FT

    flo, fhi = f(lo), f(hi)
    while fhi < 0:
        lo, flo = hi, fhi
        hi *= 1.5
        fhi = f(hi)
    while flo > 0:
        hi, fhi = lo, flo
        lo /= 1.5
        flo = f(lo)
    while (hi - lo) / hi > rtol:
        # regula falsi / bisection hybrid
        qm = lo - flo * (hi - lo) / (fhi - flo)
        if not (lo + 0.05 * (hi - lo) < qm < hi - 0.05 * (hi - lo)):
            qm = 0.5 * (lo + hi)
        fm = f(qm)
        if fm > 0:
            hi, fhi = qm, fm
        else:
            lo, flo = qm, fm
    qstar = lo - flo * (hi - lo) / (fhi - flo)
    r = run(os.path.join(WSROOT, tag), qstar, **kw)
    return {"q_max_gpm": qstar, "at_qmax": r, "history": [(q, rr[metric]) for q, rr in hist]}


if __name__ == "__main__":
    out = solve("ref")
    json.dump({"q_max_gpm": round(out["q_max_gpm"], 1), "subsidence_well_at_qmax_ft": round(out["at_qmax"]["sub_well_ft"], 4)},
              open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    json.dump(out, open(os.path.join(HERE, "run_details.json"), "w"), indent=2)
    print(out)
