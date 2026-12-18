"""HPX05 reference: monthly releases from a leaking tank tracked through a transient, seasonally pumped flow
field. GWF runs in its own simulation; PRT runs in a second simulation reading the GWF head/budget files (FMI).
Wetland cells are a PRT stop zone (IZONE 2, ISTOPZONE 2); per-particle travel-time limit 3 years
(STOPTRAVELTIME). Seasonal pumping from a STEPWISE time series.
Graded: fraction of released particles that reach the wetland within 3 years of their own release, and the
shortest travel time (d) to the wetland.
Run: python model.py | --verify | --traps
"""
import json, os, sys
import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))

YR = 365.25
MON = YR / 12.0
LX, LY, D = 2000.0, 1200.0, 20.0
TOP, BOT = 40.0, 0.0
K, SY, SS = 60.0, 0.20, 1.0e-5
POR = 0.30
H_W, H_E = 30.0, 20.0
TANK = (505.0, 605.0)
WET = (1500.0, 1700.0, 400.0, 800.0)
XW, YW = 1110.0, 690.0
QW = 3000.0                                  # m3/d, May-Sep
NYEARS = 4
TT_LIMIT = 3 * YR


def pump_ts(method="stepwise"):
    rows = []
    for y in range(NYEARS + 1):
        rows += [(y * YR + 4 * MON, -QW), (y * YR + 9 * MON, 0.0)]
    rows = [(0.0, 0.0)] + rows
    return [r for r in rows if r[0] <= NYEARS * YR + 1.0] + [(NYEARS * YR + 10.0, 0.0)]


def run_gwf(ws, nyears=NYEARS, ts_method="stepwise", nstp=4):
    sim = flopy.mf6.MFSimulation(sim_name="gwf", sim_ws=ws, exe_name=MF6)
    nper = 12 * nyears
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(MON, nstp, 1.0)] * nper, time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9, outer_maximum=200,
                         inner_maximum=300, linear_acceleration="bicgstab")
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    nc, nr = int(LX / D), int(LY / D)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=nr, ncol=nc, delr=D, delc=D, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=K, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfsto(g, iconvert=1, sy=SY, ss=SS, transient={0: True})
    xc = (np.arange(nc) + 0.5) * D
    flopy.mf6.ModflowGwfic(g, strt=np.tile(H_W + (H_E - H_W) * (xc - xc[0]) / (xc[-1] - xc[0]), (nr, 1)))
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, i, 0), H_W] for i in range(nr)] +
                                                 [[(0, i, nc - 1), H_E] for i in range(nr)])
    iw, jw = int((LY - YW) // D), int(XW // D)
    wel = flopy.mf6.ModflowGwfwel(g, stress_period_data=[[(0, iw, jw), "pump"]])
    wel.ts.initialize(filename="pump.ts", timeseries=pump_ts(), time_series_namerecord="pump",
                      interpolation_methodrecord=ts_method)
    flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    return nc, nr, iw, jw


def run_prt(ws, gws, nc, nr, nyears=NYEARS, stopzone=True, stoptraveltime=True, nstp=4):
    sim = flopy.mf6.MFSimulation(sim_name="prt", sim_ws=ws, exe_name=MF6)
    nper = 12 * nyears
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(MON, nstp, 1.0)] * nper, time_units="days")
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=1, nrow=nr, ncol=nc, delr=D, delc=D, top=TOP, botm=BOT)
    xc = (np.arange(nc) + 0.5) * D; yc = LY - (np.arange(nr) + 0.5) * D
    X, Y = np.meshgrid(xc, yc)
    iz = np.where((X > WET[0]) & (X < WET[1]) & (Y > WET[2]) & (Y < WET[3]), 2, 1)
    flopy.mf6.ModflowPrtmip(prt, porosity=POR, izone=iz)
    rp = []
    for dx in (-10.0, 0.0, 10.0):
        for dy in (-10.0, 0.0, 10.0):
            x, y = TANK[0] + dx, TANK[1] + dy
            rp.append((len(rp), (0, int((LY - y) // D), int(x // D)), x, y, 10.0))
    rel = [m * MON for m in range(12)]
    kw = {}
    if stopzone:
        kw["istopzone"] = 2
    if stoptraveltime:
        kw["stoptraveltime"] = TT_LIMIT
    else:
        kw["stoptime"] = TT_LIMIT
    prp = flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(rp), packagedata=rp, nreleasetimes=len(rel),
                                  releasetimes=[(t,) for t in rel], **kw)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv")
    flopy.mf6.ModflowPrtfmi(prt, packagedata=[("GWFHEAD", os.path.join(gws, "gwf.hds")),
                                              ("GWFBUDGET", os.path.join(gws, "gwf.cbc"))])
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.trk.csv"))
    return df, iz


def analyse(df, iz, count="stopzone", tt_from_release=True, limit=TT_LIMIT):
    nr, nc = iz.shape
    wetnodes = set((np.where(iz.ravel() == 2)[0] + 1).tolist())
    df = df.copy()
    df["pid"] = df.irpt.astype(str) + "_" + df.trelease.round(4).astype(str)
    npart = df.pid.nunique()
    if count == "stopzone":
        term = df[df.ireason == 3].groupby("pid").last()
        arr = term[term.istatus == 6]
    else:
        arr = df[df.icell.isin(wetnodes)].groupby("pid").first()
    tt = (arr.t - arr.trelease) if tt_from_release else arr.t
    ok = tt <= limit + 1e-6
    return {"fraction_reaching_wetland_3yr": float(ok.sum() / npart),
            "min_travel_time_to_wetland_d": float(tt.min()) if len(tt) else None,
            "n_particles": int(npart), "n_arrived": int(ok.sum()),
            "status_counts": {int(k): int(v) for k, v in df[df.ireason == 3].groupby("pid").last().istatus.value_counts().items()}}


def solve(tag, ts_method="stepwise", nyears=NYEARS, stopzone=True, stoptraveltime=True, count="stopzone",
          tt_from_release=True, nstp=4):
    gws = os.path.join(WORK, tag, "gwf")
    nc, nr, iw, jw = run_gwf(gws, nyears=nyears, ts_method=ts_method, nstp=nstp)
    df, iz = run_prt(os.path.join(WORK, tag, "prt"), gws, nc, nr, nyears=nyears, stopzone=stopzone,
                     stoptraveltime=stoptraveltime, nstp=nstp)
    return analyse(df, iz, count=count, tt_from_release=tt_from_release)


def solve_exchange(tag):
    """Alternative formulation: GWF and PRT in ONE simulation coupled by a GWF6-PRT6 exchange (no FMI files)."""
    ws = os.path.join(WORK, tag)
    nc, nr, iw, jw = run_gwf(ws)                      # writes and runs the GWF simulation into ws
    sim = flopy.mf6.MFSimulation.load(sim_ws=ws, exe_name=MF6, verbosity_level=0)
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=1, nrow=nr, ncol=nc, delr=D, delc=D, top=TOP, botm=BOT)
    xc = (np.arange(nc) + 0.5) * D; yc = LY - (np.arange(nr) + 0.5) * D
    X, Y = np.meshgrid(xc, yc)
    iz = np.where((X > WET[0]) & (X < WET[1]) & (Y > WET[2]) & (Y < WET[3]), 2, 1)
    flopy.mf6.ModflowPrtmip(prt, porosity=POR, izone=iz)
    rp = []
    for dx in (-10.0, 0.0, 10.0):
        for dy in (-10.0, 0.0, 10.0):
            x, y = TANK[0] + dx, TANK[1] + dy
            rp.append((len(rp), (0, int((LY - y) // D), int(x // D)), x, y, 10.0))
    rel = [m * MON for m in range(12)]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(rp), packagedata=rp, nreleasetimes=len(rel),
                            releasetimes=[(t,) for t in rel], istopzone=2, stoptraveltime=TT_LIMIT)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv")
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    return analyse(pd.read_csv(os.path.join(ws, "prt.trk.csv")), iz)


KEYS = ("fraction_reaching_wetland_3yr", "min_travel_time_to_wetland_d")

if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {"primary": solve("primary"),
               "nstp8": solve("nstp8", nstp=8),
               "no_stopzone_pathline_entry_count": solve("visit", stopzone=False, count="visit"),
               "same_simulation_gwf_prt_exchange": solve_exchange("exchange")}
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        def trap_out(name, res):
            dd = os.path.join(HERE, "traps", name); os.makedirs(dd, exist_ok=True)
            json.dump(res, open(os.path.join(dd, "trap_answer.json"), "w"), indent=1); print(name, res)
        trap_out("stoptime_instead_of_stoptraveltime", solve("t1", stoptraveltime=False))
        trap_out("travel_time_reported_as_absolute_time", solve("t2", tt_from_release=False))
        trap_out("no_stop_zone_count_terminations", solve("t3", stopzone=False))
        trap_out("pumping_ts_linear", solve("t4", ts_method="linear"))
        trap_out("flow_run_only_3_years", solve("t5", nyears=3))
    else:
        r = solve("primary")
        print(r)
        json.dump({k: r[k] for k in KEYS}, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
