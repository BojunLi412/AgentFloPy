"""EPK04 reference: 1D UZF column, kinematic-wave wetting front arrival at the water table."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
# ---- task parameters (SI: m, d) ----
LAND = 152.0          # m
WT = 146.0            # m (water table, held fixed)
BOT = 130.0           # m
KS = 1.2 / 100 * 24   # 1.2 cm/h -> m/d
THTS, THTR, THTI = 0.38, 0.06, 0.12
LAMBDA = 0.5
EPS = (2 + 3 * LAMBDA) / LAMBDA   # Brooks-Corey/Burdine exponent = 7
SURFDEP = 0.02      # m
FINF = 25.0 / 1000.0  # 25 mm/d -> m/d
TEND = 90.0           # d


def run(ws, trap=None, dt=0.1, nwavesets=40, ntrail=7):
    eps = EPS
    if trap == "eps_3_plus_2lambda":      # wrong conversion of the pore-size index
        eps = 3 + 2 * LAMBDA
    elif trap == "eps_mualem":            # Mualem form 2.5 + 2/lambda instead of Burdine
        eps = 2.5 + 2 / LAMBDA
    elif trap == "eps_inverse_lambda":
        eps = 1 / LAMBDA
    os.makedirs(ws, exist_ok=True)
    nstp = int(round(TEND / dt))
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND, nstp, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9)
    g = flopy.mf6.ModflowGwf(sim, modelname="col", newtonoptions="")
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=1, delr=1.0, delc=1.0, top=LAND, botm=BOT)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=1.0)
    flopy.mf6.ModflowGwfsto(g, iconvert=1, sy=THTS - THTR, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfic(g, strt=WT)
    flopy.mf6.ModflowGwfghb(g, stress_period_data=[((0, 0, 0), WT, 1.0e4)])
    flopy.mf6.ModflowGwfuzf(g, nuzfcells=1, ntrailwaves=ntrail, nwavesets=nwavesets,
                            packagedata=[(0, (0, 0, 0), 1, -1, SURFDEP, KS, THTR, THTS, THTI, eps)],
                            perioddata={0: [(0, FINF, 0.0, 0.5, THTR, 0.0, 0.0, 0.0)]},
                            save_flows=True)
    flopy.mf6.ModflowGwfoc(g, head_filerecord="col.hds", budget_filerecord="col.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "mf6 failed"
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "col.cbc"))
    times = np.array(cbc.get_times())
    rch = np.array([float(np.sum(r["q"])) for r in cbc.get_data(text="UZF-GWRCH")])
    assert len(rch) == nstp
    tmid = times - dt / 2.0
    thr = 0.5 * FINF
    idx = np.where(rch >= thr)[0]
    if len(idx) == 0:
        tarr = float("nan")
    else:
        i = idx[0]
        if i == 0:
            tarr = float(tmid[0])
        else:
            tarr = float(tmid[i - 1] + (thr - rch[i - 1]) / (rch[i] - rch[i - 1]) * dt)
    return {"time_recharge_half_infiltration_d": tarr}


def analytic():
    k = lambda th: KS * ((th - THTR) / (THTS - THTR)) ** EPS
    th1 = THTR + (THTS - THTR) * (FINF / KS) ** (1 / EPS)
    v = (FINF - k(THTI)) / (th1 - THTI)
    return (LAND - WT - SURFDEP / 2) / v, (LAND - WT) / v, th1, v


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans, "analytic", analytic())
