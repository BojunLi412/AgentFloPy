"""EFW04 reference: steady pumping from a leaky confined aquifer (de Glee) through a MAW well.

Layer 1: upper sand, water table held at 48 m by drains (CHD in every layer-1 cell).
Layer 2: clay aquitard 40-34 m, K = 3e-8 m/s.  Layer 3: confined sand 34-14 m, K = 20 m/d.
Well: r = 0.15 m, 30 L/s, screened over the whole lower aquifer (MAW, THIEM).
Grid: telescoping DIS, 2.5 m cells within +-150 m of the well, growing x1.15 to +-10 km.

    python model.py                      # reference
    python model.py --variant cell_head  # trap: report the layer-3 cell head at the well
    python model.py --fine 2             # refinement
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

HWT = 48.0
TOPS = [50.0, 40.0, 34.0, 14.0]
K1, K3 = 15.0, 20.0
KC = 3.0e-8 * 86400.0
Q = 30.0e-3 * 86400.0
RW = 0.15
R_PZ = 75.0


def spacing(fine=1, d0=2.5):
    d0 = d0 / fine
    ncore = int(round(150.0 / d0))
    half = [d0] * ncore
    x, d = 150.0 + d0 / 2, d0
    while x < 10000.0:
        d = min(d * (1 + 0.15 / fine), 1500.0)
        half.append(d)
        x += d
    return np.array(half[::-1] + [d0] + half)


def run(variant="reference", fine=1, d0=2.5):
    w = spacing(fine, d0)
    n = len(w)
    ic = n // 2
    xc = np.cumsum(w) - w / 2
    xc -= xc[ic]
    jpz = int(np.argmin(np.abs(xc - R_PZ)))
    assert abs(xc[jpz] - R_PZ) < 1e-6
    ws = RUNROOT / "EFW04" / f"{variant}_f{fine}_d{d0:g}"
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="efw04", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-8, inner_dvclose=1e-9,
                         linear_acceleration="bicgstab", inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="efw04", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=n, ncol=n, delr=w, delc=w, top=TOPS[0], botm=TOPS[1:])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=[K1, KC, K3])
    flopy.mf6.ModflowGwfic(gwf, strt=HWT)
    chd = [[(0, i, j), HWT] for i in range(n) for j in range(n)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=[[0, RW, TOPS[3], HWT, "THIEM", 1]],
                            connectiondata=[[0, 0, (2, ic, ic), TOPS[2], TOPS[3], 0.0, 0.0]],
                            perioddata=[[0, "rate", -Q]], head_filerecord="efw04.maw.hds")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="efw04.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    h = gwf.output.head().get_data()
    hmaw = float(gwf.maw.output.head().get_data().ravel()[0])
    hcell = float(h[2, ic, ic])
    level = hcell if variant == "cell_head" else hmaw
    res = {"wellbore_drawdown_m": HWT - level, "drawdown_pz75_m": float(HWT - h[2, ic, jpz]),
           "maw_head_m": hmaw, "cell_head_at_well_m": hcell, "n": n}
    for f in ws.glob("*.hds"):
        f.unlink()
    return res


def analytic():
    from scipy.special import k0
    T = K3 * (TOPS[2] - TOPS[3])
    c = (TOPS[1] - TOPS[2]) / KC
    B = np.sqrt(T * c)
    sw = Q / (2 * np.pi * T) * k0(RW / B)
    spz = Q / (2 * np.pi * T) * k0(R_PZ / B)
    return {"wellbore_drawdown_m": sw, "drawdown_pz75_m": spz, "B_m": B}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    ap.add_argument("--fine", type=int, default=1)
    ap.add_argument("--d0", type=float, default=2.5)
    a = ap.parse_args()
    res = run(a.variant, a.fine, a.d0)
    print(json.dumps(res, indent=1))
    print("analytic", analytic())
    if a.variant == "reference" and a.fine == 1 and a.d0 == 2.5:
        (HERE / "answer.json").write_text(json.dumps({"wellbore_drawdown_m": res["wellbore_drawdown_m"]}, indent=1))
