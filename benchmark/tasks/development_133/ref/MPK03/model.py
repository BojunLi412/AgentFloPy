"""MPK03 reference: river with an EXCESS-type headgate diversion into a leaky diagonal canal (SFR)."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
DX, NROW, NCOL = 50.0, 40, 44
NRIV, C0 = 40, 2  # river reaches, first river column (0-based)
RIV = dict(w=15.0, n=0.030, s=0.0008, rtp1=26.0, rbth=0.5, rhk=0.6)
CAN = dict(w=3.0, n=0.025, s=0.0005, rtp1=25.2, rbth=0.3, rhk=0.15, nre=25)
QIN, QMIN = 2.0, 0.8  # m3/s
HG = 15               # headgate at downstream end of river reach 15 (1-based)
GAUGE = 40            # river gauge at downstream end of reach 40


def run(ws, trap=None, dx_factor=1):
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=300, inner_maximum=300)
    g = flopy.mf6.ModflowGwf(sim, modelname="can", newtonoptions="NEWTON")
    flopy.mf6.ModflowGwfdis(g, length_units="meters", nlay=1, nrow=NROW, ncol=NCOL, delr=DX, delc=DX,
                            top=35.0, botm=-20.0)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=50.0)
    flopy.mf6.ModflowGwfic(g, strt=10.0)
    chd = [((0, i, j), 10.0) for i in range(NROW) for j in (0, NCOL - 1)]
    flopy.mf6.ModflowGwfchd(g, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(g, head_filerecord="can.hds", budget_filerecord="can.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    pd, cd = [], []
    nr, nc = NRIV, CAN["nre"]
    # river reaches in row 3 (0-based 2), columns 3..42 (1-based), west -> east
    for j in range(nr):
        con = [j] + ([j - 1] if j > 0 else []) + ([-(j + 1)] if j < nr - 1 else [])
        if j == HG - 1:
            con.append(-nr)  # canal reach 1
        rtp = RIV["rtp1"] - j * DX * RIV["s"]
        pd.append((j, (0, 2, C0 + j), DX, RIV["w"], RIV["s"], rtp, RIV["rbth"], RIV["rhk"], RIV["n"],
                   len(con) - 1, 1.0, 1 if j == HG - 1 else 0))
        cd.append(con)
    clen = DX if trap == "canal_len_cell" else DX * np.sqrt(2.0)
    for c in range(nc):
        r = nr + c
        con = [r, (HG - 1) if c == 0 else r - 1] + ([-(r + 1)] if c < nc - 1 else [])
        rtp = CAN["rtp1"] - c * DX * np.sqrt(2.0) * CAN["s"]
        pd.append((r, (0, 3 + c, C0 + HG + c), clen, CAN["w"], CAN["s"], rtp, CAN["rbth"], CAN["rhk"], CAN["n"],
                   len(con) - 1, 0.0 if c == 0 else 1.0, 0))
        cd.append(con)
    if trap == "upto_fixed":
        div = [(HG - 1, 0, nr, "UPTO")]; dq = (QIN - QMIN) * 86400.0
    else:
        div = [(HG - 1, 0, nr, "EXCESS")]; dq = QMIN * 86400.0
    kw = {} if trap == "no_time_conversion" else {"time_conversion": 86400.0}
    flopy.mf6.ModflowGwfsfr(g, nreaches=nr + nc, packagedata=pd, connectiondata=cd, diversions=div,
                            perioddata=[(0, "INFLOW", QIN * 86400.0), (HG - 1, "DIVERSION", 0, dq)],
                            stage_filerecord="can.stg", budget_filerecord="can.sfr.cbc", **kw)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "can.sfr.cbc"))
    fja = cb.get_data(text="FLOW-JA-FACE")[-1]
    gwf = cb.get_data(text="GWF")[-1]
    ext = cb.get_data(text="EXT-OUTFLOW")[-1]
    m = (fja["node"] == nr + 1) & (fja["node2"] == HG)
    qdiv = float(fja["q"][m][0]) / 86400.0
    seep = -float(gwf["q"][nr:].sum())
    qg = -float(ext["q"][ext["node"] == GAUGE][0]) / 86400.0
    h = flopy.utils.HeadFile(os.path.join(ws, "can.hds")).get_data()[0]
    stg = flopy.utils.HeadFile(os.path.join(ws, "can.stg"), text="STAGE").get_data().ravel()
    return {"canal_diversion_m3_per_s": qdiv, "canal_seepage_m3_per_d": seep, "river_gauge_m3_per_s": qg,
            "_canal_end_m3_s": -float(ext["q"][ext["node"] == nr + nc][0]) / 86400.0,
            "_max_head_under_river": float(h[2].max()), "_river_seep_m3_d": -float(gwf["q"][:nr].sum()),
            "_canal_depth1": float(stg[nr] - CAN["rtp1"])}


def clean(d):
    return {k: v for k, v in d.items() if not k.startswith("_")}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump(clean(ans), open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)
