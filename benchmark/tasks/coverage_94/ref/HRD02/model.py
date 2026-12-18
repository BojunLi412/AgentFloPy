"""HRD02 reference: hanging barrier wall, foundation drain and one extraction well; smallest rate for full
capture of the source area (GWF + PRT, steady state).

Units: feet and days.  Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
"""
import json
import os
import shutil
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

GAL_PER_FT3 = 7.48052
GPM = 1440.0 / GAL_PER_FT3        # 1 gpm = 192.5 ft3/d
NLAY, NROW, NCOL, DELTA = 4, 50, 60, 20.0
TOP = 100.0
BOTM = [86.0, 72.0, 65.0, 37.0]
K_SAND = 300.0 / GAL_PER_FT3                            # 300 gpd/ft2 -> 40.10 ft/d (layers 1 and 2)
K_SILT = 11.0 / GAL_PER_FT3                             # 11 gpd/ft2 -> 1.47 ft/d   (layer 3)
K_GRAV = 9425.0 / GAL_PER_FT3 / (BOTM[2] - BOTM[3])     # 9425 gpd/ft over 28 ft -> 45.0 ft/d (layer 4)
KH = [K_SAND, K_SAND, K_SILT, K_GRAV]
KV_RATIO = 0.1
PORO = [0.25, 0.25, 0.35, 0.22]
RETARD = [5.0, 5.0, 12.0, 3.0]
H_WEST = 97.0
RIV_STAGE, RIV_COND, RIV_BOT = 94.0, 400.0, 90.0                  # river: layer 1, column 60, all rows
RCH = 9.0 / 12.0 / 365.0                                # 9 in/yr -> ft/d
DRN_ROWS, DRN_COLS, DRN_ELEV, DRN_COND = (24, 27), (40, 41), 95.1, 60.0   # foundation drain, layer 1
WALL_K = 1.0e-7 / 30.48 * 86400.0                       # 1e-7 cm/s -> 2.835e-4 ft/d
WALL_B = 3.0                                            # ft
WALL_ROWS = (8, 43)                                     # rows 8..43, on the faces between columns 52 and 53
WALL_LAYERS = (1, 2)                                    # ground surface down to elevation 72 ft
WELL = (2, 26, 48)                                      # layer, row, column (1-based)
SRC_ROWS, SRC_COLS, Z_REL = (14, 37), (28, 33), 90.0    # 144 release points, elevation 90 ft
Q_TEST_GPM = 6.0
Q_RATED_GPM = 20.0


def tmp_base():
    """Folder for throw-away run directories: $RD_TMP if it exists, else the system temp folder."""
    d = os.environ.get("RD_TMP")
    return d if d and os.path.isdir(d) else tempfile.gettempdir()


def run(q_gpm, wall_layers=WALL_LAYERS, iflowface=True, stop_weak=False, extend=True, perlen=1.0, kh=None, rch=RCH,
        refine=1, keep=False, ws=None, hydchr=None, retard=RETARD, newton=True, zrel=Z_REL, gpm=GPM,
        well_layer=WELL[0], wall_col=52, rch_face=True, dvclose=1e-9, separate=False, riv_cond=RIV_COND, wall_rows=WALL_ROWS):
    ws = Path(ws or tempfile.mkdtemp(prefix="hrd02_", dir=tmp_base()))
    ws.mkdir(parents=True, exist_ok=True)
    kh = list(kh or KH)
    f = refine
    nrow, ncol, delta = NROW * f, NCOL * f, DELTA / f
    sim = flopy.mf6.MFSimulation(sim_name="hrd02", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON" if newton else None)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=dvclose, inner_dvclose=dvclose / 10, rcloserecord=dvclose * 10,
                               outer_maximum=500, inner_maximum=500, linear_acceleration="BICGSTAB",
                               complexity="MODERATE")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=nrow, ncol=ncol, delr=delta, delc=delta, top=TOP, botm=BOTM,
                            length_units="feet")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0, 0], k=kh, k33=[v * KV_RATIO for v in kh],
                            save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=H_WEST)
    aux = ["IFLOWFACE"] if iflowface else None
    chd = [((k, i, 0), H_WEST) for k in range(NLAY) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD")
    if iflowface and rch_face:
        flopy.mf6.ModflowGwfrcha(gwf, recharge=rch, auxiliary=["IFLOWFACE"], aux=-1.0, pname="RCH")
    else:
        flopy.mf6.ModflowGwfrcha(gwf, recharge=rch, pname="RCH")
    rcells = [(0, i, j) for i in range(nrow) for j in range((NCOL - 1) * f, NCOL * f)]
    rc = riv_cond / f / f
    riv = [(c, RIV_STAGE, rc, RIV_BOT, -1.0) for c in rcells] if iflowface else [(c, RIV_STAGE, rc, RIV_BOT) for c in rcells]
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv, auxiliary=aux, pname="RIV")
    dcells = [(0, i, j) for i in range((DRN_ROWS[0] - 1) * f, DRN_ROWS[1] * f)
              for j in range((DRN_COLS[0] - 1) * f, DRN_COLS[1] * f)]
    assert len(dcells) == 8 * f * f
    dc = DRN_COND / f / f
    drn = [(c, DRN_ELEV, dc, -1.0) for c in dcells] if iflowface else [(c, DRN_ELEV, dc) for c in dcells]
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=drn, auxiliary=aux, pname="DRN")
    hc = hydchr if hydchr is not None else WALL_K / WALL_B
    jw = wall_col * f - 1                                         # barrier between columns wall_col and wall_col+1
    hfb = [((k - 1, i, jw), (k - 1, i, jw + 1), hc) for k in wall_layers
           for i in range((wall_rows[0] - 1) * f, wall_rows[1] * f)]
    if wall_rows == WALL_ROWS and wall_col == 52:                 # what the request states
        assert len(hfb) == len(wall_layers) * 36 * f and 36 * DELTA == 720.0 and (wall_col * DELTA) == 1040.0
    assert len(rcells) == NROW * f * f and NCOL == 60
    if hfb:
        flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=hfb)
    wk, wi, wj = well_layer - 1, WELL[1] - 1, WELL[2] - 1
    wcells = [(wk, i, j) for i in range(wi * f, (wi + 1) * f) for j in range(wj * f, (wj + 1) * f)]
    if q_gpm > 0:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(c, -q_gpm * gpm / len(wcells)) for c in wcells], pname="EW")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    # ---- particle tracking (same simulation with a GWF-PRT exchange; or, as a check, a second simulation
    #      that reads the saved heads and budget through FMI)
    if separate:
        sim.write_simulation(silent=True)
        ok, _ = sim.run_simulation(silent=True)
        assert ok
        simf = sim
        sim = flopy.mf6.MFSimulation(sim_name="hrd02p", sim_ws=str(ws / "prt"), exe_name=MF6)
        flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)], time_units="days")
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=NLAY, nrow=nrow, ncol=ncol, delr=delta, delc=delta, top=TOP, botm=BOTM)
    if separate:
        flopy.mf6.ModflowPrtfmi(prt, packagedata=[("GWFHEAD", "../gwf.hds"), ("GWFBUDGET", "../gwf.cbc")])
    poro = np.ones((NLAY, nrow, ncol)) * np.array(PORO)[:, None, None]
    ret = np.ones((NLAY, nrow, ncol)) * np.array(retard)[:, None, None]
    flopy.mf6.ModflowPrtmip(prt, porosity=poro, retfactor=ret)
    rel = []
    n = 0
    for r in range(SRC_ROWS[0], SRC_ROWS[1] + 1):
        for c in range(SRC_COLS[0], SRC_COLS[1] + 1):
            x = (c - 0.5) * DELTA
            y = (NROW - r + 0.5) * DELTA
            i, j = int((NROW * DELTA - y) // delta), int(x // delta)
            rel.append((n, (0, i, j), x, y, zrel))
            n += 1
    assert n == 144
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=n, packagedata=rel, perioddata={0: ["FIRST"]}, pname="PRP",
                            extend_tracking=extend, stop_at_weak_sink=stop_weak, exit_solve_tolerance=1e-7)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv", track_release=True, track_terminate=True)
    if not separate:
        flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, buff = sim.run_simulation(silent=True)
    rt = time.time() - t0
    assert ok, f"MF6 failed in {ws}"
    trk = pd.read_csv((ws / "prt" if separate else ws) / "prt.trk.csv")
    end = trk.sort_values(["irpt", "t"]).groupby("irpt").tail(1).set_index("irpt")
    assert len(end) == n
    nodes_w = [c[0] * nrow * ncol + c[1] * ncol + c[2] + 1 for c in wcells]
    nodes_d = [c[0] * nrow * ncol + c[1] * ncol + c[2] + 1 for c in dcells]
    icell = end["icell"].to_numpy()
    status = end["istatus"].to_numpy()
    done = ~np.isin(status, (1, 10))                              # 1 active, 10 stopped by the end of the simulation
    in_well = np.isin(icell, nodes_w) & done
    in_drn = np.isin(icell, nodes_d) & done & ~in_well
    nodes_r = [c[0] * nrow * ncol + c[1] * ncol + c[2] + 1 for c in rcells]
    in_east = np.isin(icell, nodes_r) & done
    tt = (end["t"] - end["trelease"]).to_numpy()
    hf = flopy.utils.HeadFile(str(ws / "gwf.hds"))
    hds = hf.get_data()
    hf.close()
    cbc = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
    qdrn = float(cbc.get_data(text="DRN")[0]["q"].sum())
    qriv = cbc.get_data(text="RIV")[0]["q"]
    res = {
        "n": n, "captured": int(in_well.sum()), "drain": int(in_drn.sum()), "east": int(in_east.sum()),
        "other": int(n - in_well.sum() - in_drn.sum() - in_east.sum()),
        "status_counts": {int(k): int(v) for k, v in zip(*np.unique(status, return_counts=True))},
        "median_tt_captured_yr": float(np.median(tt[in_well]) / 365.0) if in_well.any() else None,
        "max_tt_captured_yr": float(np.max(tt[in_well]) / 365.0) if in_well.any() else None,
        "head_well": float(np.mean([hds[c] for c in wcells])), "head_min_l1": float(hds[0].min()),
        "drain_flow_ft3d": qdrn, "riv_out": float(qriv[qriv < 0].sum()), "riv_in": float(qriv[qriv > 0].sum()), "runtime_s": rt,
    }
    cbc.close()
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return res


def search_qmin(lo=0, hi=40, **kw):
    """Smallest whole number of gpm at which all particles end in the well cell (bisection, then a check of
    monotonicity is done separately in verify.py)."""
    n_runs = 0
    r_hi = run(hi, **kw)
    n_runs += 1
    if r_hi["captured"] < r_hi["n"]:
        return None, n_runs
    while hi - lo > 1:
        mid = (lo + hi) // 2
        r = run(mid, **kw)
        n_runs += 1
        if r["captured"] == r["n"]:
            hi = mid
        else:
            lo = mid
    return hi, n_runs


def answers(**kw):
    qmin, n_runs = search_qmin(**kw)
    r6 = run(Q_TEST_GPM, **kw)
    r20 = run(Q_RATED_GPM, **kw)
    return {"q_min_gpm": qmin, "capture_fraction_6gpm": r6["captured"] / r6["n"],
            "median_travel_time_20gpm_yr": r20["median_tt_captured_yr"],
            "_captured_20gpm": r20["captured"], "_drain_6gpm": r6["drain"], "_n_runs": n_runs + 2}


KEYS = ["q_min_gpm", "capture_fraction_6gpm", "median_travel_time_20gpm_yr"]

if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "scan":
        kw = eval("dict(%s)" % sys.argv[2]) if len(sys.argv) > 2 else {}
        for q in (eval(sys.argv[3]) if len(sys.argv) > 3 else range(0, 31, 2)):
            r = run(q, **kw)
            print(q, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items() if k not in ("runtime_s", "n")})
    else:
        t0 = time.time()
        a = answers()
        (HERE / "answer.json").write_text(json.dumps({k: (round(a[k], 4) if isinstance(a[k], float) else a[k]) for k in KEYS}, indent=1))
        print(a, "wall time", round(time.time() - t0, 1), "s")
