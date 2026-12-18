"""MPK07 reference: construction dewatering MAW in an unconfined alluvial valley; pumped water piped (MVR)
into Mill Creek (SFR, Manning routing). Steady pre-pumping period, then 60 days of pumping.
Answers: creek flow at the downstream gauge and the water level in the dewatering well at day 60."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LX, LY = 2000.0, 1500.0
TOP, BOT = 32.0, 0.0
K, SY, SS = 25.0, 0.15, 1.0e-5
RCH = 6.0 * 0.0254 / 365.25            # 6 in/yr -> m/d
YC = 1100.0                            # creek line (y from south edge)
RTP0, SLOPE = 27.0, 0.0015             # streambed top at x=0, channel slope
WID, RBTH, RHK, MAN = 6.0, 0.5, 0.3, 0.035
QIN = 40.0 * 86.4                      # 40 L/s
XW, YW = 1000.0, 850.0                 # dewatering well
RW = 12.0 * 0.0254 / 2
QP = 25.0 * 86.4                       # 25 L/s
XD = 600.0                             # discharge point on creek
TP = 60.0


def run(ws, trap=None, dx=10.0, nstp=30, tsmult=1.1):
    ncol, nrow = int(LX / dx), int(LY / dx)
    xc = (np.arange(ncol) + 0.5) * dx
    yc = LY - (np.arange(nrow) + 0.5) * dx          # row 0 at north
    ic = int(np.argmin(abs(yc - YC)))
    iw, jw = int(np.argmin(abs(yc - YW))), int(np.argmin(abs(xc - XW)))
    jd = int(np.argmin(abs(xc - XD)))
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2, perioddata=[(1.0, 1, 1.0), (TP, nstp, tsmult)])
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-5, inner_dvclose=1e-7, outer_maximum=300,
                         linear_acceleration="bicgstab")
    g = flopy.mf6.ModflowGwf(sim, modelname="dw", save_flows=True, newtonoptions="under_relaxation")
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=K)
    iconv = 0 if trap == "iconvert0" else 1
    flopy.mf6.ModflowGwfsto(g, iconvert=iconv, sy=SY, ss=SS, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfic(g, strt=26.0)
    flopy.mf6.ModflowGwfrcha(g, recharge=RCH)
    pd, cd = [], []
    for j in range(ncol):
        rtp = RTP0 - SLOPE * xc[j]
        pd.append((j, (0, ic, j), dx, WID, SLOPE, rtp, RBTH, RHK, MAN, 1 if j in (0, ncol - 1) else 2, 1.0, 0))
        c = [j]
        if j > 0: c.append(j - 1)
        if j < ncol - 1: c.append(-(j + 1))
        cd.append(c)
    kw = {} if trap == "no_time_conversion" else {"time_conversion": 86400.0}
    flopy.mf6.ModflowGwfsfr(g, pname="sfr", mover=True, save_flows=True, nreaches=ncol, packagedata=pd,
                            connectiondata=cd, perioddata={0: [(0, "INFLOW", QIN)]},
                            stage_filerecord="dw.sfr.stg", budget_filerecord="dw.sfr.cbc", **kw)
    flopy.mf6.ModflowGwfmaw(g, pname="maw", mover=True, save_flows=True,
                            head_filerecord="dw.maw.hds", budget_filerecord="dw.maw.cbc",
                            packagedata=[(0, RW, BOT, 26.0, "THIEM", 1)],
                            connectiondata=[(0, 0, (0, iw, jw), TOP, BOT, 0.0, 0.0)],
                            perioddata={0: [(0, "RATE", 0.0)], 1: [(0, "RATE", -QP)]})
    flopy.mf6.ModflowGwfmvr(g, maxmvr=1, maxpackages=2, packages=[("maw",), ("sfr",)],
                            perioddata={1: [("maw", 0, "sfr", jd, "FACTOR", 1.0)]})
    flopy.mf6.ModflowGwfoc(g, head_filerecord="dw.hds", budget_filerecord="dw.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    hf = flopy.utils.HeadFile(os.path.join(ws, "dw.maw.hds"), text="HEAD")
    hw = hf.get_data(totim=hf.get_times()[-1]).ravel()[0]
    if trap == "cell_head":
        h = flopy.utils.HeadFile(os.path.join(ws, "dw.hds"))
        hw = h.get_data(totim=h.get_times()[-1])[0, iw, jw]
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "dw.sfr.cbc"))
    t = cb.get_times()[-1]
    ext = cb.get_data(text="EXT-OUTFLOW", totim=t)[0]
    qout = -float(np.asarray(ext["q"])[-1])
    stg = flopy.utils.HeadFile(os.path.join(ws, "dw.sfr.stg"), text="STAGE")
    s = stg.get_data(totim=stg.get_times()[-1]).ravel()
    return {"gauge_flow_L_per_s": qout / 86.4, "well_water_level_m": float(hw),
            "_depth_mid": float(s[ncol // 2] - (RTP0 - SLOPE * xc[ncol // 2]))}


if __name__ == "__main__":
    d = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(d, "run"))
    print(ans)
    ans = {k: v for k, v in ans.items() if not k.startswith("_")}
    json.dump(ans, open(os.path.join(d, "answer.json"), "w"), indent=1)
