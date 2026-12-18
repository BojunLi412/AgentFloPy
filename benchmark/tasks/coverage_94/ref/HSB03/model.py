"""HSB03 reference: compaction at an extensometer site from the water-level record of two aquifers (column model).

Units: metres, days.  Reads ../../inputs/HSB03/water_levels.csv, writes answer.json next to this file.
The inelastic specific storage of the clay is the value the solver has to ask for (key file: clarifications).
Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
"""
import json, os, shutil, sys, time
import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
INPUTS = os.path.abspath(os.path.join(HERE, "..", "..", "inputs", "HSB03"))

# ---- numbers stated in the request -------------------------------------------------------------------------------
Z_TOP_UPPER, Z_TOP_AQT, Z_BOT_AQT, Z_BOT_LOWER = -10.0, -35.0, -65.0, -115.0   # m above sea level
N_AQT = 15                                   # aquitard layers of 2 m
KV_SAND = 5.0                                # m/d
KV_CLAY_MS = 2.0e-10                         # m/s  (to be converted)
SSKE_SAND, THETA_SAND = 4.0e-6, 0.30
SSKE_CLAY, THETA_CLAY = 1.2e-5, 0.45
B_INTERBEDS_LOWER = 6.0                      # m of the same clay as thin interbeds in the lower aquifer
SSKV_CLAY = 4.5e-4                           # 1/m  <-- NOT in the request: the answer to the solver's question
LIMIT_MM = 150.0
LOW_DATE = "2008-09-15"
BETA, GAMMAW = 4.6512e-10, 9806.65
STEPS_PER_INTERVAL = 60                      # time steps per interval between two measurements (about 3 days)


def build_and_run(ws, sskv=SSKV_CLAY, kv_clay=KV_CLAY_MS * 86400.0, driver="ghb", steps=STEPS_PER_INTERVAL, n_aqt=N_AQT,
                  steady_start=True, strt_uniform=None, beta=BETA, ghb_cond=1.0e4, ts_method="linear", keep=False):
    shutil.rmtree(ws, ignore_errors=True)
    rec = pd.read_csv(os.path.join(INPUTS, "water_levels.csv"))
    days = rec["days"].values.astype(float)
    up, lo = rec["head_upper_m"].values, rec["head_lower_m"].values
    assert len(rec) == 61 and days[0] == 0 and days[-1] == 10958
    nint = len(days) - 1
    dz = (Z_TOP_AQT - Z_BOT_AQT) / n_aqt
    assert abs(Z_TOP_AQT - Z_BOT_AQT - 30.0) < 1e-9
    nlay = n_aqt + 2
    botm = [Z_TOP_AQT] + [Z_TOP_AQT - dz * (i + 1) for i in range(n_aqt)] + [Z_BOT_LOWER]
    sim = flopy.mf6.MFSimulation(sim_name="hsb03", sim_ws=ws, exe_name=MF6)
    # simulation time = record days + 1 (period 1 is a 1-day steady-state period for the starting equilibrium)
    off = 1.0 if steady_start else 0.0
    perioddata = ([(1.0, 1, 1.0)] if steady_start else []) + [(float(days[i + 1] - days[i]), steps, 1.0) for i in range(nint)]
    flopy.mf6.ModflowTdis(sim, nper=len(perioddata), perioddata=perioddata, time_units="days", start_date_time="1990-03-15")
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=1e-10, outer_maximum=200,
                         inner_maximum=200, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="hsb03", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=1, delr=1.0, delc=1.0, top=Z_TOP_UPPER, botm=botm, length_units="meters")
    kv = [KV_SAND] + [kv_clay] * n_aqt + [KV_SAND]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=kv, k33=kv)
    if strt_uniform is None:
        zc = np.array([0.5 * (Z_TOP_UPPER + Z_TOP_AQT)] + [Z_TOP_AQT - dz * (i + 0.5) for i in range(n_aqt)] + [0.5 * (Z_BOT_AQT + Z_BOT_LOWER)])
        strt = np.interp(-zc, [-Z_TOP_AQT, -Z_BOT_AQT], [up[0], lo[0]])          # equilibrium profile (also the steady solution)
    else:
        strt = np.full(nlay, strt_uniform)
    flopy.mf6.ModflowGwfic(gwf, strt=strt.reshape(nlay, 1, 1))
    if steady_start:
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, steady_state={0: True}, transient={1: True})
    else:
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, transient={0: True})
    tsu = [(0.0, float(up[0]))] + [(float(d + off), float(v)) for d, v in zip(days, up)] if steady_start else [(float(d), float(v)) for d, v in zip(days, up)]
    tsl = [(0.0, float(lo[0]))] + [(float(d + off), float(v)) for d, v in zip(days, lo)] if steady_start else [(float(d), float(v)) for d, v in zip(days, lo)]
    tsdata = [(a[0], a[1], b[1]) for a, b in zip(tsu, tsl)]
    if driver == "ghb":
        p = flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: [((0, 0, 0), "h_upper", ghb_cond), ((nlay - 1, 0, 0), "h_lower", ghb_cond)]})
    else:   # trap: constant-head cells do not compact
        p = flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((0, 0, 0), "h_upper"), ((nlay - 1, 0, 0), "h_lower")]})
    p.ts.initialize(filename="hsb03.heads.ts", timeseries=tsdata, time_series_namerecord=["h_upper", "h_lower"],
                    interpolation_methodrecord=[ts_method, ts_method])
    pk = [(i, (i + 1, 0, 0), "nodelay", 0.0, dz, 1.0, sskv, SSKE_CLAY, THETA_CLAY, 999.0, 999.0) for i in range(n_aqt)]
    pk.append((n_aqt, (nlay - 1, 0, 0), "nodelay", 0.0, B_INTERBEDS_LOWER, 1.0, sskv, SSKE_CLAY, THETA_CLAY, 999.0, 999.0))
    obs = {"hsb03.csub.obs.csv": [(f"c{k + 1}", "compaction-cell", (k, 0, 0)) for k in range(nlay)]}
    flopy.mf6.ModflowGwfcsub(gwf, head_based=True, gammaw=GAMMAW, beta=beta, ninterbeds=len(pk),
                             cg_ske_cr=[SSKE_SAND] + [0.0] * n_aqt + [SSKE_SAND], cg_theta=[THETA_SAND] + [THETA_CLAY] * n_aqt + [THETA_SAND],
                             packagedata=pk, observations=obs)
    flopy.mf6.ModflowUtlobs(gwf, continuous={"hsb03.head.obs.csv": [(f"h{k + 1}", "head", (k, 0, 0)) for k in range(nlay)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="hsb03.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    rt = time.time() - t0
    assert ok, "MF6 failed: " + open(os.path.join(ws, "mfsim.lst")).read()[-600:]
    co = pd.read_csv(os.path.join(ws, "hsb03.csub.obs.csv"))
    ho = pd.read_csv(os.path.join(ws, "hsb03.head.obs.csv"))
    t = co["time"].values - off                         # record days
    c = co[[f"C{k + 1}" for k in range(nlay)]].values * 1000.0   # mm
    if steady_start:                                    # drop the steady-state row (compaction is not computed in it)
        t, c, hh = t[1:], c[1:], ho[[f"H{k + 1}" for k in range(nlay)]].values[1:]
    else:
        hh = ho[[f"H{k + 1}" for k in range(nlay)]].values
    tt = np.concatenate([[0.0], t]); cc = np.vstack([np.zeros(nlay), c])
    tot, aqt = cc.sum(axis=1), cc[:, 1:n_aqt + 1].sum(axis=1)
    t_low = float(rec.loc[rec["date"] == LOW_DATE, "days"].iloc[0])
    i_low = int(np.argmin(np.abs(tt - t_low)))
    assert abs(tt[i_low] - t_low) < 1e-6 and abs(tt[-1] - days[-1]) < 1e-6
    idx = np.where(tot >= LIMIT_MM)[0]
    t_lim = float("nan")
    if len(idx):
        i = idx[0]
        t_lim = float(tt[i - 1] + (LIMIT_MM - tot[i - 1]) / (tot[i] - tot[i - 1]) * (tt[i] - tt[i - 1]))
    res = {"compaction_total_mm": float(tot[-1]), "compaction_aquitard_mm": float(aqt[-1]),
           "compaction_after_2008_low_mm": float(tot[-1] - tot[i_low]), "days_to_150mm": t_lim,
           "_upper_sand_mm": float(cc[-1, 0]), "_lower_aquifer_mm": float(cc[-1, -1]), "_total_at_2008_low_mm": float(tot[i_low]),
           "_head_err_upper_lower_at_end_m": [float(hh[-1, 0] - up[-1]), float(hh[-1, -1] - lo[-1])],
           "_min_head_lower_m": float(hh[:, -1].min()), "_runtime_s": rt,
           "_t": tt.tolist(), "_tot": tot.tolist(), "_h_end": hh[-1].tolist()}
    if not keep:
        for f in os.listdir(ws):
            if f.endswith((".hds", ".cbc", ".bin")):
                os.remove(os.path.join(ws, f))
    return res


KEYS = ["compaction_total_mm", "compaction_aquitard_mm", "compaction_after_2008_low_mm", "days_to_150mm"]
SERIES = ("_t", "_tot", "_h_end")

if __name__ == "__main__":
    t0 = time.time()
    res = build_and_run(os.path.join(HERE, "run_ref"))
    ans = {k: round(float(res[k]), 3) for k in KEYS}
    ans["verified"] = True
    ans["issues"] = []
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in SERIES}, indent=1))
    print("wall time %.1f s" % (time.time() - t0))
