"""EFW03 reference: confined strip aquifer cut by a thin clay-filled fault (HFB), steady state.

1 row (strip width 400 m), 150 columns of 10 m; reservoir = CHD column 1 (centre x=5 m), ditch = CHD
column 150 (centre x=1495 m); fault on the face x=600 m between the columns centred at 595 m and 605 m.
HFB hydraulic characteristic = K_fault / fault thickness.

    python model.py                       # reference
    python model.py --variant hydchr_is_K # trap: K of the fault entered as the hydraulic characteristic
"""
import argparse
import json
import os
from pathlib import Path

import flopy

HERE = Path(__file__).resolve().parent
RUNROOT = Path(os.environ.get("FW_RUNROOT", "/opt/agentflopy/scratch/bench4_flow_runs"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

K = 25.0                  # m/d
TOP, BOT = 20.0, 8.0      # 12 m confined aquifer
W = 400.0                 # strip width
H_RES, H_DITCH = 45.0, 38.0
KF = 6.0e-6 / 100.0 * 86400.0   # 6e-6 cm/s -> m/d
WF = 30.0 / 100.0               # 30 cm -> m


def run(variant="reference", dx=10.0):
    ws = RUNROOT / "EFW03" / f"{variant}_dx{dx:g}"
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="efw03", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="efw03", save_flows=True)
    # 150 columns of 10 m, centres at 5, 15, ..., 1495 m; reservoir = first column, ditch = last column
    ncol = int(round(1500.0 / dx))
    jf = int(round(600.0 / dx))  # face between columns jf-1 (centre 595) and jf (centre 605)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=ncol, delr=dx, delc=W, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K)
    flopy.mf6.ModflowGwfic(gwf, strt=41.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), H_RES], [(0, 0, ncol - 1), H_DITCH]])
    hydchr = KF if variant == "hydchr_is_K" else KF / WF
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=[[(0, 0, jf - 1), (0, 0, jf), hydchr]])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="efw03.hds", budget_filerecord="efw03.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    h = gwf.output.head().get_data()[0, 0, :]
    chd = gwf.output.budget().get_data(text="CHD")[0]
    q = {int(n): float(v) for n, v in zip(chd["node"], chd["q"])}
    return {"Q_ditch_m3_per_d": -q[ncol], "dh_fault_m": float(h[jf - 1] - h[jf]),
            "h595": float(h[jf - 1]), "h605": float(h[jf])}


def analytic(dx=10.0):
    T = K * (TOP - BOT)
    Lw = 600.0 - dx / 2           # from reservoir node (x=dx/2) to fault
    Le = (1500.0 - dx / 2) - 600.0
    rf = WF / (KF * (TOP - BOT))
    q = (H_RES - H_DITCH) / (Lw / T + rf + Le / T)
    h595 = H_RES - q * (Lw - dx / 2) / T
    h605 = H_DITCH + q * (Le - dx / 2) / T
    return {"Q_ditch_m3_per_d": q * W, "dh_fault_m": h595 - h605, "h595": h595, "h605": h605}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    a = ap.parse_args()
    res = run(a.variant)
    print(json.dumps(res, indent=1))
    print("analytic", json.dumps(analytic(), indent=1))
    if a.variant == "reference":
        (HERE / "answer.json").write_text(json.dumps({k: res[k] for k in ("Q_ditch_m3_per_d", "dh_fault_m")}, indent=1))
