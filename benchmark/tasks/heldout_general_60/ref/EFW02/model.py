"""EFW02 reference: Theis drawdown in a confined aquifer (transient, DIS telescoping grid).

    python model.py                          # reference (writes answer.json)
    python model.py --variant ss_equals_S    # trap: storativity entered as specific storage
    python model.py --fine 2                 # refinement (half spacing, double steps)
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
RUNROOT = Path(os.environ.get("FW_RUNROOT", "/opt/agentflopy/scratch/bench4_flow_runs"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

B = 18.0                       # aquifer thickness, m
KH = 1.2e-4 * 86400.0          # m/d
S = 3.0e-4                     # storativity
Q = 15.0e-3 * 86400.0          # L/s -> m3/d
R_OBS = 120.0
T1, T2 = 0.25, 1.5             # 6 h, 36 h in days
H0 = 50.0


def spacing(fine=1):
    d0 = 2.0 / fine
    ncore = int(round(150.0 / d0))
    core = [d0] * ncore           # from the centre cell edge outward
    grow, x, d = [], 150.0 + d0 / 2, d0
    while x < 6000.0:
        d = min(d * (1 + 0.15 / fine), 1000.0)
        grow.append(d)
        x += d
    half = core + grow
    widths = half[::-1] + [d0] + half
    return np.array(widths)


def run(variant="reference", fine=1):
    w = spacing(fine)
    n = len(w)
    ic = n // 2
    xc = np.cumsum(w) - w / 2
    xc -= xc[ic]
    jobs = int(np.argmin(np.abs(xc - R_OBS)))
    assert abs(xc[jobs] - R_OBS) < 1e-6, xc[jobs]
    ws = RUNROOT / "EFW02" / f"{variant}_f{fine}"
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="efw02", sim_ws=str(ws), exe_name=MF6)
    nstp1, nstp2 = 60 * fine, 60 * fine
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(T1, nstp1, 1.08 ** (1 / fine)), (T2 - T1, nstp2, 1.03 ** (1 / fine))])
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-7, inner_dvclose=1e-8,
                         linear_acceleration="cg")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="efw02")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=w, delc=w, top=30.0, botm=12.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=KH)
    ss = S if variant == "ss_equals_S" else S / B
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=ss, sy=0.0, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [[(0, ic, ic), -Q]]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="efw02.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    hd = gwf.output.head()
    h1 = hd.get_data(kstpkper=(nstp1 - 1, 0))[0, ic, jobs]
    h2 = hd.get_data(kstpkper=(nstp2 - 1, 1))[0, ic, jobs]
    # outer-boundary check: drawdown at the domain edge
    hedge = hd.get_data(kstpkper=(nstp2 - 1, 1))[0, ic, -1]
    for f in ws.glob("*.hds"):
        f.unlink()
    return {"drawdown_obs_6h_m": float(H0 - h1), "drawdown_obs_36h_m": float(H0 - h2),
            "edge_drawdown_m": float(H0 - hedge), "ncell": n * n}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    ap.add_argument("--fine", type=int, default=1)
    a = ap.parse_args()
    res = run(a.variant, a.fine)
    print(json.dumps(res, indent=1))
    if a.variant == "reference" and a.fine == 1:
        (HERE / "answer.json").write_text(json.dumps({k: res[k] for k in ("drawdown_obs_6h_m", "drawdown_obs_36h_m")}, indent=1))
