"""EPK06 reference: gaining stream collecting recharge from a strip aquifer (SFR, steady)."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
FT, IN = 0.3048, 0.0254
LX, LY, DX = 1500.0, 3000.0, 50.0
K_FTD, R_INYR, QIN_CFS = 25.0, 10.0, 5.0
W, RBTH, RHK, N, S, RTP1 = 6.0, 0.5, 1.5, 0.04, 0.0005, 20.0


def run(ws, trap=None, dx=DX):
    ncol, nrow = int(LX / dx), int(LY / dx)
    k = K_FTD * FT if trap != "k_ft_as_m" else K_FTD
    rch = R_INYR * IN / 365.25
    qin = QIN_CFS * FT**3 * 86400.0
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=200)
    g = flopy.mf6.ModflowGwf(sim, modelname="st", newtonoptions="NEWTON")
    flopy.mf6.ModflowGwfdis(g, length_units="meters", nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx,
                            top=40.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=k)
    flopy.mf6.ModflowGwfic(g, strt=22.0)
    flopy.mf6.ModflowGwfrcha(g, recharge=rch)
    flopy.mf6.ModflowGwfoc(g, head_filerecord="st.hds", budget_filerecord="st.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    # stream in column 1, along the full length, flowing from row 1 to row nrow
    yc = (np.arange(nrow) + 0.5) * dx
    rtp = RTP1 - (yc - 0.5 * DX) * S
    pd, cd = [], []
    for i in range(nrow):
        con = [i] + ([i - 1] if i > 0 else []) + ([-(i + 1)] if i < nrow - 1 else [])
        pd.append((i, (0, i, 0), dx, W, S, rtp[i], RBTH, RHK, N, len(con) - 1, 1.0, 0))
        cd.append(con)
    kw = {"time_conversion": 86400.0}
    flopy.mf6.ModflowGwfsfr(g, nreaches=nrow, packagedata=pd, connectiondata=cd,
                            perioddata=[(0, "INFLOW", qin)], stage_filerecord="st.stg",
                            budget_filerecord="st.sfr.cbc", **kw)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "st.sfr.cbc"))
    ext = cb.get_data(text="EXT-OUTFLOW")[-1]
    qout = -float(ext["q"][ext["node"] == nrow][0]) / 86400.0
    h = flopy.utils.HeadFile(os.path.join(ws, "st.hds")).get_data()[0]
    # head at the east boundary cell centred at y = 1475 m (row 30 of the 50-m grid)
    ymid = 1475.0
    i = int(ymid // dx)
    hm = float(h[i, -1]) if abs((i + 0.5) * dx - ymid) < 1e-6 else float(0.5 * (h[i - 1, -1] + h[i, -1]))
    return {"outlet_flow_m3_per_s": qout, "head_east_mid_m": hm,
            "_stream_cell_head_mid": float(h[i, 0]), "_recharge_m3_s": rch * LX * LY / 86400.0,
            "_qin_m3_s": qin / 86400.0}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")},
              open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)
