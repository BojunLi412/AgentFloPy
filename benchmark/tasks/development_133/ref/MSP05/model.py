"""MSP05 reference: seasonal irrigation pumping (monthly metered rates via a STEPWISE time series) in a leaky
two-aquifer system; OBS output used for a time-to-threshold and a water-table drawdown."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
GPM = 3.785411784e-3 * 1440.0      # US gpm -> m3/d
N, D = 101, 100.0
TOP, BOTM = 40.0, [22.0, 16.0, -14.0]
KH, KV = [15.0, 0.01, 12.0], [3.0, 0.0005, 2.4]
SY1 = 0.18
SS = [1.0e-5, 2.0e-4, 3.0e-4 / 30.0]     # aquifer storativity 3e-4 over 30 m
H0 = 35.0
MONTHS = [("Apr", 30, 250.0), ("May", 31, 600.0), ("Jun", 30, 900.0), ("Jul", 31, 1100.0),
          ("Aug", 31, 800.0), ("Sep", 30, 300.0), ("Oct-Dec", 92, 0.0)]
OBS_COL = 50 + 4       # 400 m east of the well (well in the centre cell, row 50 col 50)
THRESH = 4.5


def run(ws, dt=0.25, ss3=SS[2], sy1=SY1, iconv1=1, steps_per_month=None, ts_method="stepwise"):
    sim = flopy.mf6.MFSimulation(sim_name="msp05", sim_ws=ws, exe_name=MF6)
    pd = []
    for _, ndays, _ in MONTHS:
        nst = steps_per_month if steps_per_month else int(round(ndays / dt))
        pd.append((float(ndays), nst, 1.0))
    flopy.mf6.ModflowTdis(sim, nper=len(pd), perioddata=pd)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="")
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         linear_acceleration="bicgstab")
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=N, ncol=N, delr=D, delc=D, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfnpf(gwf, k=KH, k33=KV, icelltype=[1, 0, 0])
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[iconv1, 0, 0], ss=[SS[0], SS[1], ss3], sy=[sy1, 0.0, 0.0], transient=True)
    chd = [[(k, i, j), H0] for k in (0,) for i in range(N) for j in range(N) if i in (0, N - 1) or j in (0, N - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    wel = flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(2, 50, 50), "pumping"]])
    t, ts = 0.0, []
    for _, ndays, gpm in MONTHS:
        ts.append((t, -gpm * GPM))
        t += ndays
    ts.append((t, 0.0))
    wel.ts.initialize(filename="pumping.ts", timeseries=ts, time_series_namerecord="pumping",
                      interpolation_methodrecord=ts_method)
    flopy.mf6.ModflowUtlobs(gwf, continuous={"obs.csv": [("ow1_deep", "head", (2, 50, OBS_COL)),
                                                         ("ow2_shallow", "head", (0, 50, OBS_COL))]})
    flopy.mf6.ModflowGwfoc(gwf)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    o = np.genfromtxt(os.path.join(ws, "obs.csv"), delimiter=",", names=True)
    tt = np.concatenate([[0.0], o["time"]])
    dd1 = np.concatenate([[0.0], H0 - o["OW1_DEEP"]])
    dd2 = np.concatenate([[0.0], H0 - o["OW2_SHALLOW"]])
    i = np.argmax(dd1 >= THRESH)
    t_cross = float(np.interp(THRESH, dd1[i - 1:i + 1], tt[i - 1:i + 1])) if dd1.max() >= THRESH else float("nan")
    t_sep = 183.0
    return {"time_ow1_drawdown_4p5m_d": t_cross, "ow2_drawdown_end_sep_m": float(np.interp(t_sep, tt, dd2)),
            "_max_dd1": float(dd1.max()), "_t_max_dd1": float(tt[np.argmax(dd1)])}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    print(ans)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=1)
