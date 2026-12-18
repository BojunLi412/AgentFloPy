"""HPX01 reference: nitrate source-area capture by a supply well (GWF 3-layer steady -> PRT, one simulation).

Particles are released at the water table of every cell of a 300 m x 300 m field. Recharge enters through
the top face of the uppermost active cell (RCH auxiliary IFLOWFACE = -1); tracking continues beyond the
end of the steady period (EXTEND_TRACKING); a particle counts as captured when it enters the well cell
(STOP_AT_WEAK_SINK - the well cell is a weak sink). Units in the request: ft/d, in/yr, US gpm.
Graded: capture fraction and median travel time (years) of captured particles.
Run: python model.py | --verify | --traps
"""
import json, os, sys
import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))

FT = 0.3048
GPM = 3.785411784e-3 * 1440.0
INYR = 0.0254 / 365.25
YR = 365.25
LX, LY, D = 3000.0, 2000.0, 50.0
ELEV = [60.0, 40.0, 35.0, 0.0]                  # land surface, L1 bottom, L2 bottom, L3 bottom
KH_FT = [30.0, 0.05, 120.0]                      # ft/d
KV_RATIO = [0.25, 1.0, 0.1]                      # Kv/Kh
POR = [0.30, 0.42, 0.22]
RCH_IN = 10.0                                    # in/yr
H_WEST_L3 = 56.0                                 # regional inflow boundary (layer 3, west edge)
RIV_STAGE, RIV_BOT, RIV_COND = 47.0, 45.0, 2000.0  # east column, layer 1 (cond per cell, m2/d)
Q_GPM = 55.0
XW, YW = 2025.0, 1025.0                          # well, layer 3
FIELD = (600.0, 900.0, 850.0, 1150.0)


def build_run(ws, iflowface=True, extend=True, stop_weak=True, k_units_ok=True, perlen=1.0, count="terminate",
              d=D, local_z=1.0, qfac=1.0, kfac=1.0):
    ncol, nrow = int(LX / d), int(LY / d)
    cf = FT if k_units_ok else 1.0
    sim = flopy.mf6.MFSimulation(sim_name="hpx01", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    ims = flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-9, inner_dvclose=1e-10,
                               outer_maximum=300, inner_maximum=500, linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwf"])
    botm = [np.full((nrow, ncol), z) for z in ELEV[1:]]
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nrow, ncol=ncol, delr=d, delc=d, top=ELEV[0], botm=botm)
    kh = [k * cf * kfac for k in KH_FT]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=kh, k33=[k * r for k, r in zip(kh, KV_RATIO)])
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(2, i, 0), H_WEST_L3] for i in range(nrow)])
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[[(0, i, ncol - 1), RIV_STAGE, RIV_COND * d / 50.0, RIV_BOT]
                                                     for i in range(nrow)])
    r = RCH_IN * INYR
    if iflowface:
        rec = [[(0, i, j), r, -1] for i in range(nrow) for j in range(ncol)]
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rec, auxiliary=["IFLOWFACE"])
    else:
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[(0, i, j), r] for i in range(nrow) for j in range(ncol)])
    iw, jw = int((LY - YW) // d), int(XW // d)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(2, iw, jw), -Q_GPM * GPM * qfac]])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=3, nrow=nrow, ncol=ncol, delr=d, delc=d, top=ELEV[0], botm=botm)
    flopy.mf6.ModflowPrtmip(prt, porosity=POR)
    rp = []
    for i in range(nrow):
        for j in range(ncol):
            xc, yc = (j + 0.5) * d, LY - (i + 0.5) * d
            if FIELD[0] < xc < FIELD[1] and FIELD[2] < yc < FIELD[3]:
                for dy in (d / 4, -d / 4):          # four particles per cell, at the quarter points
                    for dx in (-d / 4, d / 4):
                        rp.append((len(rp), (0, i, j), xc + dx, yc + dy, local_z))
    kw = {"local_z": True}
    if extend: kw["extend_tracking"] = True
    if stop_weak: kw["stop_at_weak_sink"] = True
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(rp), packagedata=rp, perioddata={0: ["FIRST"]}, **kw)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv")
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.trk.csv"))
    wnode = 2 * nrow * ncol + iw * ncol + jw + 1
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc"))
    fja = cbc.get_data(text="FLOW-JA-FACE")[0].ravel()
    grb = flopy.mf6.utils.MfGrdFile(os.path.join(ws, "gwf.dis.grb"))
    n0 = wnode - 1
    fl = fja[grb.ia[n0] + 1:grb.ia[n0 + 1]]
    term = df[df.ireason == 3].groupby("irpt").last()
    if count == "terminate":
        cap = term[term.icell == wnode]
        tt = (cap.t - cap.trelease).values
    else:
        cap = df[df.icell == wnode].groupby("irpt").first()
        tt = (cap.t - cap.trelease).values
    npart = len(rp)
    h = flopy.utils.HeadFile(os.path.join(ws, "gwf.hds")).get_data()
    return {"capture_fraction": len(cap) / npart,
            "median_travel_time_captured_yr": float(np.median(tt) / YR) if len(cap) else None,
            "n_captured": int(len(cap)), "n_particles": npart, "well_cell_weak_sink": bool((fl < 0).any()),
            "well_cell_outflow_m3d": float(-fl[fl < 0].sum()), "Q_m3d": Q_GPM * GPM,
            "status_counts": {int(k): int(v) for k, v in term.istatus.value_counts().items()},
            "min_wt_minus_L1bot": float((h[0][h[0] < 1e20] - ELEV[1]).min())}


KEYS = ("capture_fraction", "median_travel_time_captured_yr")

if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {"primary": build_run(os.path.join(WORK, "primary")),
               "no_stop_pathline_visit": build_run(os.path.join(WORK, "visit"), stop_weak=False, count="visit"),
               "long_period_no_extend": build_run(os.path.join(WORK, "long"), extend=False, perlen=1.0e6)}
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        def trap_out(name, res):
            dd = os.path.join(HERE, "traps", name); os.makedirs(dd, exist_ok=True)
            json.dump(res, open(os.path.join(dd, "trap_answer.json"), "w"), indent=1); print(name, res)
        trap_out("rch_without_iflowface", build_run(os.path.join(WORK, "t1"), iflowface=False))
        trap_out("x_rch_without_iflowface_release_localz0.95", build_run(os.path.join(WORK, "t1b"), iflowface=False, local_z=0.95))
        trap_out("no_extend_tracking_1day_period", build_run(os.path.join(WORK, "t2"), extend=False))
        trap_out("weak_sink_pass_through", build_run(os.path.join(WORK, "t3"), stop_weak=False))
        trap_out("k_not_converted_from_ft_per_d", build_run(os.path.join(WORK, "t4"), k_units_ok=False))
    else:
        r = build_run(os.path.join(WORK, "primary"))
        print(r)
        json.dump({k: r[k] for k in KEYS}, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
