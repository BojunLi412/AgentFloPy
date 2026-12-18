"""EFW05 reference: kinematic-wave travel of steady infiltration through a thick vadose zone (UZF).

Single-column GWF model (one 1 m x 1 m cell, top = land surface 100 m, bottom 60 m) with a UZF cell;
water table held at 80 m by a high-conductance GHB (stands for the regional water table, which the
task says is unaffected).  Transient, 1095 daily steps.

    python model.py                         # reference
    python model.py --variant no_sto   # trap: STO omitted because the water table is fixed -> steady state, UZF bypassed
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

TOP, BOT, HWT = 100.0, 60.0, 80.0
VKS = 1.2 / 100.0 * 24.0      # 1.2 cm/h -> m/d
THTR, THTS, THTI = 0.06, 0.38, 0.12
EPS = 7.0
FINF = 2.5 / 1000.0           # 2.5 mm/d
NDAYS = 1095


def run(variant="reference", nsub=1):
    ws = RUNROOT / "EFW05" / f"{variant}_n{nsub}"
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="efw05", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(float(NDAYS), NDAYS * nsub, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="efw05", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=1.0, delc=1.0, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=10.0)
    if variant != "no_sto":   # trap: no STO package -> MF6 runs the period as steady state
        flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=0.32, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=HWT)
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[(0, 0, 0), HWT, 1.0e6]])
    uzf_pd = [[0, (0, 0, 0), 1, -1, 0.1, VKS, THTR, THTS, THTI, EPS]]
    flopy.mf6.ModflowGwfuzf(gwf, nuzfcells=1, ntrailwaves=7, nwavesets=40, packagedata=uzf_pd,
                            perioddata={0: [[0, FINF, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]]},
                            budget_filerecord="efw05.uzf.cbc", save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="efw05.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    cbc = gwf.output.budget()
    times = np.array(cbc.get_times())
    rch = np.array([float(r["q"].sum()) for r in cbc.get_data(text="UZF-GWRCH")])  # m3/d into the 1 m2 cell
    # first time at which recharge reaches 50 % of the infiltration rate (linear interpolation in time,
    # each value being the step average assigned to the step end)
    dt = np.diff(np.concatenate([[0.0], times]))
    idx = int(np.argmax(rch >= 0.5 * FINF))
    if rch[idx] < 0.5 * FINF:
        t50 = float("nan")
    elif idx == 0:
        t50 = float(times[0] - dt[0] * (rch[0] - 0.5 * FINF) / max(rch[0], 1e-30))
        t50 = max(t50, 0.0)
    else:
        # within step idx the front arrived; step-average recharge = K_i*(f) + FINF*(1-f) for arrival
        # fraction f of the step -> arrival time inside the step
        r0 = rch[idx - 1]
        frac_after = (rch[idx] - r0) / (FINF - r0)
        t50 = float(times[idx] - frac_after * dt[idx])
    cum = float(np.sum(rch * dt)) * 1000.0  # mm over 1 m2
    for f in ws.glob("*.cbc"):
        f.unlink()
    return {"t_recharge_arrival_d": t50, "cum_recharge_3yr_mm": cum}


def analytic():
    se_in = (FINF / VKS) ** (1.0 / EPS)
    th_in = THTR + (THTS - THTR) * se_in
    ki = VKS * ((THTI - THTR) / (THTS - THTR)) ** EPS
    v = (FINF - ki) / (th_in - THTI)
    D = TOP - HWT
    ta = D / v
    cum = (ki * ta + FINF * (NDAYS - ta)) * 1000.0
    return {"t_recharge_arrival_d": ta, "cum_recharge_3yr_mm": cum, "theta_in": th_in, "K_i": ki, "v": v}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    ap.add_argument("--nsub", type=int, default=1)
    a = ap.parse_args()
    res = run(a.variant, a.nsub)
    print(json.dumps(res, indent=1))
    print("analytic", analytic())
    if a.variant == "reference" and a.nsub == 1:
        (HERE / "answer.json").write_text(json.dumps(res, indent=1))
