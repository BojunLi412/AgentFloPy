"""MPK02 reference: transient stream depletion by a pumping well near a meandering SFR stream."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
DX = 50.0
NCOL, NROW = 60, 48
SINU, W, RBTH, RHK, N, SLOPE, RTP1, QIN = 1.4, 10.0, 1.0, 0.4, 0.035, 0.0008, 22.0, 0.5
SCOL = 9            # stream column (0-based) -> x = 475 m
WROW, WCOL = 24, 17  # well cell (0-based) -> x = 875 m, y = 1225 m
GAUGE = 28           # gauge at downstream end of reach 28 (1-based)
QW = 25.0            # L/s
RCH = 300.0          # mm/yr


def run(ws, trap=None, dt=1.0, tsmult=1.0, pump=True):
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    nstp = int(round(365.0 / dt))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2,
                          perioddata=[(1.0, 1, 1.0), (365.0, nstp, tsmult)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=300, inner_maximum=300)
    g = flopy.mf6.ModflowGwf(sim, modelname="dep", newtonoptions="NEWTON")
    flopy.mf6.ModflowGwfdis(g, length_units="meters", nlay=1, nrow=NROW, ncol=NCOL, delr=DX, delc=DX,
                            top=30.0, botm=0.0)
    xc = (np.arange(NCOL) + 0.5) * DX
    k = np.where(xc < 1500.0, 20.0, 6.0)[None, :].repeat(NROW, axis=0)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=k)
    flopy.mf6.ModflowGwfic(g, strt=22.0)
    iconv = 0 if trap == "confined_storage" else 1
    flopy.mf6.ModflowGwfsto(g, iconvert=iconv, sy=0.15, ss=1e-5, steady_state={0: True},
                            transient={1: True})
    flopy.mf6.ModflowGwfrcha(g, recharge=RCH / 1000.0 / 365.25)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[((0, i, NCOL - 1), 24.0) for i in range(NROW)])
    flopy.mf6.ModflowGwfwel(g, stress_period_data={0: [], 1: [((0, WROW, WCOL), -QW * 86.4 if pump else 0.0)]})
    flopy.mf6.ModflowGwfoc(g, head_filerecord="dep.hds", budget_filerecord="dep.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    rlen = DX if trap == "rlen_valley" else DX * SINU
    pd, cd = [], []
    for i in range(NROW):
        con = [i] + ([i - 1] if i > 0 else []) + ([-(i + 1)] if i < NROW - 1 else [])
        rtp = RTP1 - (i + 0.0) * DX * SINU * SLOPE
        pd.append((i, (0, i, SCOL), rlen, W, SLOPE, rtp, RBTH, RHK, N, len(con) - 1, 1.0, 0))
        cd.append(con)
    flopy.mf6.ModflowGwfsfr(g, nreaches=NROW, packagedata=pd, connectiondata=cd,
                            perioddata=[(0, "INFLOW", QIN * 86400.0)], time_conversion=86400.0,
                            stage_filerecord="dep.stg", budget_filerecord="dep.sfr.cbc")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "dep.sfr.cbc"))
    times = np.array(cb.get_times())
    fja = cb.get_data(text="FLOW-JA-FACE")
    gwf = cb.get_data(text="GWF")
    def gauge_q(rec):  # flow from reach GAUGE to GAUGE+1 (node numbers 1-based)
        m = (rec["node"] == GAUGE) & (rec["node2"] == GAUGE + 1)
        return -float(rec["q"][m][0])  # outflow from GAUGE is negative in its own record
    qg = np.array([gauge_q(r) for r in fja])
    leak = np.array([float(r["q"].sum()) for r in gwf])  # + = aquifer -> stream
    out = {}
    for tday in (60.0, 365.0):
        it = int(np.argmin(np.abs(times - (1.0 + tday))))
        assert abs(times[it] - 1.0 - tday) < 1e-6
        if trap == "total_exchange":
            out[f"depletion_{int(tday)}d_L_per_s"] = (leak[0] - leak[it]) / 86.4
        else:
            out[f"depletion_{int(tday)}d_L_per_s"] = (qg[0] - qg[it]) / 86.4
    out["_gauge_base_m3_s"] = qg[0] / 86400.0
    out["_total_exch_dep_365_L_s"] = (leak[0] - leak[-1]) / 86.4
    return out


def clean(d):
    return {k: v for k, v in d.items() if not k.startswith("_")}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump(clean(ans), open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)
