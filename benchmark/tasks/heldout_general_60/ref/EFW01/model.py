"""EFW01 reference: unconfined strip aquifer between two canals with recharge (steady, Dupuit).

Primary model: 1-row DIS, 241 columns of 5 m, canals = CHD in first/last column, recharge on
interior columns only, ICELLTYPE=1 (water table).  Writes answer.json next to this script.

    python model.py                 # reference
    python model.py --variant confined   # trap run (ICELLTYPE left at default 0)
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

L = 1200.0          # canal axis to canal axis, m
H_WEST, H_EAST = 22.0, 20.0
TOP, BOT = 30.0, 0.0
K = 1.5e-4 * 86400.0           # m/s -> m/d
R = 450.0 / 1000.0 / 365.0     # mm/yr -> m/d


def run(variant="reference", dx=5.0):
    ncol = int(round(L / dx)) + 1
    ws = RUNROOT / "EFW01" / f"{variant}_dx{dx:g}"
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="efw01", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9,
                         outer_maximum=200, inner_maximum=300)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="efw01", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=TOP, botm=BOT)
    icelltype = 0 if variant == "confined" else 1
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icelltype, k=K, save_specific_discharge=False)
    flopy.mf6.ModflowGwfic(gwf, strt=21.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), H_WEST], [(0, 0, ncol - 1), H_EAST]],
                            boundnames=True, save_flows=True)
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[(0, 0, j), R] for j in range(1, ncol - 1)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="efw01.hds", budget_filerecord="efw01.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    h = gwf.output.head().get_data()[0, 0, :]
    chd = gwf.output.budget().get_data(text="CHD")[0]
    # CHD flow: negative = water leaving the aquifer into the canal
    q = {int(n): float(v) for n, v in zip(chd["node"], chd["q"])}
    q_west = -q[1] / 1.0        # per metre of canal (delc = 1 m)
    q_east = -q[ncol] / 1.0
    return {"h_max_m": float(h.max()), "q_west_m2_per_d": q_west, "q_east_m2_per_d": q_east,
            "x_hmax_m": float(np.argmax(h) * dx)}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    ap.add_argument("--dx", type=float, default=5.0)
    a = ap.parse_args()
    res = run(a.variant, a.dx)
    print(json.dumps(res, indent=1))
    if a.variant == "reference" and a.dx == 5.0:
        out = {k: res[k] for k in ("h_max_m", "q_west_m2_per_d", "q_east_m2_per_d")}
        (HERE / "answer.json").write_text(json.dumps(out, indent=1))
