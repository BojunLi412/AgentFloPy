"""EPK02 reference: normal depth in a lined rectangular flood channel (SFR, Manning)."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
FT = 0.3048
Q_CFS, W_FT, S_FT_PER_MI, N = 500.0, 80.0, 2.64, 0.035
NREACH, DX, GAUGE, Z_GAUGE = 30, 200.0, 15, 152.00  # gauge = reach 15 (1-based)


def run(ws, trap=None, dx=DX):
    q = Q_CFS * FT**3 * 86400.0          # m3/d
    w = W_FT * FT
    s = S_FT_PER_MI / 5280.0             # ft/ft = m/m
    nre = int(round(NREACH * DX / dx))
    g1 = int(round((GAUGE - 0.5) * DX / dx + 0.5))  # reach containing gauge centre
    xc = (np.arange(nre) + 0.5) * dx
    xg = (GAUGE - 0.5) * DX
    rtp = Z_GAUGE + (xg - xc) * s
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="simple")
    g = flopy.mf6.ModflowGwf(sim, modelname="ch")
    flopy.mf6.ModflowGwfdis(g, length_units="meters", nlay=1, nrow=1, ncol=nre, delr=dx, delc=200.0,
                            top=160.0, botm=100.0)
    flopy.mf6.ModflowGwfnpf(g, k=5.0)
    flopy.mf6.ModflowGwfic(g, strt=140.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[((0, 0, j), 140.0) for j in range(nre)])
    flopy.mf6.ModflowGwfoc(g, head_filerecord="ch.hds", budget_filerecord="ch.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    pd, cd = [], []
    for j in range(nre):
        con = [j] + ([j - 1] if j > 0 else []) + ([-(j + 1)] if j < nre - 1 else [])
        pd.append((j, (0, 0, j), dx, w, s, rtp[j], 0.3, 0.0, N, len(con) - 1, 1.0, 0))
        cd.append(con)
    kw = {} if trap == "no_time_conversion" else {"time_conversion": 86400.0}
    flopy.mf6.ModflowGwfsfr(g, nreaches=nre, packagedata=pd, connectiondata=cd,
                            perioddata=[(0, "INFLOW", q)], stage_filerecord="ch.stg",
                            budget_filerecord="ch.sfr.cbc", maximum_depth_change=1e-7, **kw)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    stg = flopy.utils.HeadFile(os.path.join(ws, "ch.stg"), text="STAGE").get_data().ravel()
    d = stg[g1 - 1] - rtp[g1 - 1]
    # stage at the gauge location itself (reach centre may differ from gauge only when refined)
    stage_g = Z_GAUGE + d
    return {"depth_gauge_m": float(d), "stage_gauge_m": float(stage_g),
            "velocity_gauge_m_per_s": float(q / 86400.0 / (w * d))}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)
