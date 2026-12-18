"""MPX01 reference: capture of a sewer-leak plume by a weak-sink municipal well (regional 2-layer model, PRT).

GWF (steady, 100 m cells, 2 layers, heterogeneous) + PRT in the same simulation.
Capture = particle enters the cell containing the well (STOP_AT_WEAK_SINK). Tracking extended
beyond the end of the steady-state period (EXTEND_TRACKING).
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
GPM = 3.785411784e-3 * 1440.0     # US gpm -> m3/d
INYR = 0.0254 / 365.25            # in/yr -> m/d
LX, LY = 4000.0, 3000.0
TOP, B1, B2 = 100.0, 88.0, 58.0
K1, K2, KLENS = 15.0, 260.0, 20.0  # ft/d
N1, N2 = 0.32, 0.24
H_W, H_E = 97.0, 93.0
RCH_IN = 8.0                       # in/yr
QW_GPM = 100.0
XW, YW = 2850.0, 1450.0
LENS = (1500.0, 2200.0, 1800.0, 2600.0)  # x0, x1, y0, y1 (layer 2)
NP = 41
XREL, Y0, Y1, ZREL = 1250.0, 1100.5, 1700.5, 75.0   # no release point on a cell face
YR = 365.25


def build_run(ws, d=100.0, stop_weak=True, extend=True, units_ok=True, qfac=1.0, kfac=1.0, perlen=1.0,
              count="terminate"):
    ncol, nrow = int(LX / d), int(LY / d)
    cf = FT if units_ok else 1.0       # trap variant: K left in ft/d (only K unconverted)
    qconv = GPM
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    X, Y = np.meshgrid(xc, yc)
    k2 = np.full((nrow, ncol), K2 * cf)
    inlens = (X > LENS[0]) & (X < LENS[1]) & (Y > LENS[2]) & (Y < LENS[3])
    k2[inlens] = KLENS * cf
    k = np.array([np.full((nrow, ncol), K1 * cf), k2]) * kfac
    sim = flopy.mf6.MFSimulation(sim_name="mpx01", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    ims = flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-9, inner_dvclose=1e-10,
                               outer_maximum=200, inner_maximum=500, linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwf"])
    botm = [np.full((nrow, ncol), B1), np.full((nrow, ncol), B2)]
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=nrow, ncol=ncol, delr=d, delc=d, top=TOP, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=k, k33=0.1 * k, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=95.0)
    chd = [[(l, i, 0), H_W] for l in range(2) for i in range(nrow)] + \
          [[(l, i, ncol - 1), H_E] for l in range(2) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH_IN * INYR)
    iw, jw = int((LY - YW) // d), int(XW // d)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(1, iw, jw), -QW_GPM * qconv * qfac]])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=2, nrow=nrow, ncol=ncol, delr=d, delc=d, top=TOP, botm=botm)
    flopy.mf6.ModflowPrtmip(prt, porosity=[N1, N2])
    ys = np.linspace(Y0, Y1, NP)
    rp = [(p, (1, int((LY - y) // d), int(XREL // d)), XREL, y, ZREL) for p, y in enumerate(ys)]
    kw = {}
    if extend: kw["extend_tracking"] = True
    if stop_weak: kw["stop_at_weak_sink"] = True
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=NP, packagedata=rp, perioddata={0: ["FIRST"]}, **kw)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv")
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.trk.csv"))
    wnode = nrow * ncol + iw * ncol + jw + 1
    # weak-sink check: does the well cell have an outflow face?
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc"))
    fja = cbc.get_data(text="FLOW-JA-FACE")[0].ravel()
    grb = flopy.mf6.utils.MfGrdFile(os.path.join(ws, "gwf.dis.grb"))
    ia, ja = grb.ia, grb.ja
    n0 = wnode - 1
    fl = fja[ia[n0] + 1:ia[n0 + 1]]
    weak = bool((fl < 0).any())
    term = df[df.ireason == 3].groupby("irpt").last()
    if count == "terminate":       # correct with STOP_AT_WEAK_SINK: terminated in the well cell
        cap = term[term.icell == wnode]
        tt = (cap.t - cap.trelease).values
        ncap = len(cap)
    else:                          # 'visit': first entry into the well cell anywhere along the pathline
        v = df[df.icell == wnode].groupby("irpt").first()
        tt = (v.t - v.trelease).values
        ncap = len(v)
    return {"capture_fraction": ncap / NP,
            "median_travel_time_captured_yr": float(np.median(tt) / YR) if ncap else None,
            "n_captured": int(ncap), "well_cell_is_weak_sink": weak,
            "well_cell_outflow_m3d": float(-fl[fl < 0].sum()), "Q_m3d": QW_GPM * qconv * qfac,
            "status_counts": term.istatus.value_counts().to_dict()}


if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {}
        out["primary"] = build_run(os.path.join(WORK, "primary"))
        out["pathline_visit_count_no_stop"] = build_run(os.path.join(WORK, "visit"), stop_weak=False, count="visit")
        out["Q_plus1pct"] = build_run(os.path.join(WORK, "qp"), qfac=1.01)
        out["Q_minus1pct"] = build_run(os.path.join(WORK, "qm"), qfac=0.99)
        out["K_plus2pct"] = build_run(os.path.join(WORK, "kp"), kfac=1.02)
        out["K_minus2pct"] = build_run(os.path.join(WORK, "km"), kfac=0.98)
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        def trap_out(name, res):
            dd = os.path.join(HERE, "traps", name); os.makedirs(dd, exist_ok=True)
            json.dump(res, open(os.path.join(dd, "trap_answer.json"), "w"), indent=1); print(name, res)
        trap_out("weak_sink_pass_through", build_run(os.path.join(WORK, "t1"), stop_weak=False))
        trap_out("k_not_converted_from_ft_per_d", build_run(os.path.join(WORK, "t2"), units_ok=False))
        trap_out("no_extend_tracking_1day_period", build_run(os.path.join(WORK, "t3"), extend=False))
    else:
        r = build_run(os.path.join(WORK, "primary"))
        print(r)
        json.dump({k: r[k] for k in ("capture_fraction", "median_travel_time_captured_yr")},
                  open(os.path.join(HERE, "answer.json"), "w"), indent=1)
