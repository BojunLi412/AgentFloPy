"""EPK07 reference: Hortonian runoff (UZF rejected infiltration) routed by MVR to an SFR channel."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
IN = 0.0254
NROW, NCOL, D = 12, 9, 40.0          # 12 x 9 cells of 40 m; channel in column 9 (index 8)
TOP, BOT, WT = 30.0, 0.0, 12.0
RAIN = 0.45 * IN * 24                  # 0.45 in/h -> m/d
VKS_CLAY = 0.20 * IN * 24              # clay loam 0.20 in/h
VKS_SILT = 0.65 * IN * 24              # silt loam 0.65 in/h
QIN = 3.5                              # cfs upstream inflow
CFS = 0.3048 ** 3                      # m3/s per cfs


def soil(i, j):
    # clay loam: rows 1-7 (index 0-6) in columns 1-5 (index 0-4); remainder silt loam
    return "clay" if (i <= 6 and j <= 4) else "silt"


def run(ws, trap=None):
    os.makedirs(ws, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9)
    g = flopy.mf6.ModflowGwf(sim, modelname="fld")
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=5.0)
    flopy.mf6.ModflowGwfic(g, strt=WT)
    flopy.mf6.ModflowGwfghb(g, stress_period_data=[((0, i, j), WT, 1.0e4) for i in range(NROW) for j in range(NCOL)])
    uz, pdat, mv = [], [], []
    n = 0
    for i in range(NROW):
        for j in range(NCOL - 1):
            vks = VKS_CLAY if soil(i, j) == "clay" else VKS_SILT
            if trap == "vks_in_per_day":
                vks = vks / 24.0
            uz.append((n, (0, i, j), 1, -1, 0.05, vks, 0.08, 0.42, 0.20, 4.0))
            pdat.append((n, RAIN, 0.0, 1.0, 0.08, 0.0, 0.0, 0.0))
            mv.append(("uzf", n, "sfr", i, "FACTOR", 1.0))
            n += 1
    flopy.mf6.ModflowGwfuzf(g, pname="uzf", mover=True, nuzfcells=n, ntrailwaves=7, nwavesets=40,
                            packagedata=uz, perioddata={0: pdat}, save_flows=True)
    rd, cd = [], []
    for i in range(NROW):
        rd.append((i, (0, i, NCOL - 1), D, 6.0, 0.002, TOP - 1.0 - 0.002 * D * i, 0.5, 0.0, 0.035,
                   (1 if i in (0, NROW - 1) else 2), 1.0, 0))
        c = [i]
        if i > 0:
            c.append(i - 1)
        if i < NROW - 1:
            c.append(-(i + 1))
        cd.append(c)
    flopy.mf6.ModflowGwfsfr(g, pname="sfr", mover=True, nreaches=NROW, packagedata=rd, connectiondata=cd,
                            time_conversion=86400.0,
                            perioddata={0: [(0, "INFLOW", QIN * CFS * 86400.0)]},
                            budget_filerecord="fld.sfr.cbc", save_flows=True)
    flopy.mf6.ModflowGwfmvr(g, maxmvr=len(mv), maxpackages=2, packages=[("uzf",), ("sfr",)],
                            perioddata={0: mv})
    flopy.mf6.ModflowGwfoc(g, head_filerecord="fld.hds", budget_filerecord="fld.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "mf6 failed"
    sb = flopy.utils.CellBudgetFile(os.path.join(ws, "fld.sfr.cbc"))
    ext = sb.get_data(text="EXT-OUTFLOW")[-1]
    qout = -float(np.sum(ext["q"])) / 86400.0
    return {"outlet_flow_cfs": qout / CFS}


def analytic():
    area = D * D
    rej = 0.0
    for i in range(NROW):
        for j in range(NCOL - 1):
            vks = VKS_CLAY if soil(i, j) == "clay" else VKS_SILT
            rej += max(RAIN - vks, 0.0) * area
    return QIN + rej / 86400.0 / CFS


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans, "analytic", analytic())
