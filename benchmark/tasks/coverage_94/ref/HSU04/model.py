"""HSU04 reference: fraction of the tannery footprint whose recharge ends in well W-5, and drawdown at N-2,
over the 30 parameter sets.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Model units: metres, days. GWF (steady) + PRT in one simulation per parameter set, plus a no-pumping GWF run.
"""
from __future__ import annotations

import csv
import json
import shutil
import tempfile
import time
from pathlib import Path

import flopy
import numpy as np
from matplotlib.path import Path as MplPath

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "HSU04"

NROW, NCOL, D = 40, 60, 50.0
TOP, BOT1, BOT2 = 30.0, 10.0, -5.0
Q_LS = 6.5
WELL_XY = (2125.0, 1025.0)      # layer 2, row 20, column 43
N2_XY = (1775.0, 775.0)         # layer 2, row 25, column 36
RIV_DEPTH = 1.5                 # river bottom below stage
POROSITY = 0.25
LATTICE = 20.0                  # release lattice spacing, points at 10, 30, 50, ... m
YEAR = 365.25


def geometry(refine: int = 1):
    gj = json.loads((INP / "site.geojson").read_text())
    polys = {f["properties"]["name"]: np.array(f["geometry"]["coordinates"][0]) for f in gj["features"]}
    d = D / refine
    nrow, ncol = NROW * refine, NCOL * refine
    xc = (np.arange(ncol) + 0.5) * d
    yc = NROW * D - (np.arange(nrow) + 0.5) * d
    X, Y = np.meshgrid(xc, yc)
    # the active area is defined on the 50 m grid (cell centre inside the outline); finer grids keep that area
    xc0 = (np.arange(NCOL) + 0.5) * D
    yc0 = NROW * D - (np.arange(NROW) + 0.5) * D
    X0, Y0 = np.meshgrid(xc0, yc0)
    act0 = MplPath(polys["valley_outline"]).contains_points(np.column_stack([X0.ravel(), Y0.ravel()])).reshape(NROW, NCOL)
    act = np.repeat(np.repeat(act0, refine, axis=0), refine, axis=1)
    lx = np.arange(LATTICE / 2, NCOL * D, LATTICE)
    ly = np.arange(LATTICE / 2, NROW * D, LATTICE)
    LXg, LYg = np.meshgrid(lx, ly)
    pts = np.column_stack([LXg.ravel(), LYg.ravel()])
    pts = pts[MplPath(polys["tannery_footprint"]).contains_points(pts)]
    riv = []
    with open(INP / "river_cells.csv") as f:
        for r in csv.DictReader(f):
            riv.append((int(r["row"]) - 1, int(r["column"]) - 1, float(r["stage_m"])))
    return dict(d=d, nrow=nrow, ncol=ncol, xc=xc, yc=yc, act=act, act0=act0, pts=pts, riv=riv, refine=refine)


def read_sets():
    with open(INP / "parameter_sets.csv") as f:
        return [dict(k1=float(r["K_sand_m_per_d"]), k2=float(r["K_gravel_m_per_d"]), rch=float(r["recharge_mm_per_yr"]),
                     criv=float(r["riverbed_conductance_m2_per_d"])) for r in csv.DictReader(f)]


def cell_of(g, x, y):
    return int((NROW * D - y) // g["d"]), int(x // g["d"])


def simulate(p: dict, g: dict, *, pumping: bool = True, track: bool = True, iflowface: bool = True,
             extend: bool = True, perlen: float = 1.0, zloc: float = 1.0, q_m3d: float | None = None,
             rch_md: float | None = None, newton: bool = True, exit_tol: float = 1e-7, keep: str | None = None) -> dict:
    ws = Path(keep) if keep else Path(tempfile.mkdtemp(prefix="hsu04_"))
    d, nrow, ncol, act = g["d"], g["nrow"], g["ncol"], g["act"]
    rf = g["refine"]
    sim = flopy.mf6.MFSimulation(sim_name="hsu04", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(perlen, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON" if newton else None)
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=[1e-6, "STRICT"],
                               linear_acceleration="BICGSTAB", outer_maximum=300, inner_maximum=300, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    idom = np.repeat(act[None].astype(int), 2, axis=0)
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=nrow, ncol=ncol, delr=d, delc=d, top=TOP, botm=[BOT1, BOT2], idomain=idom)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=[p["k1"], p["k2"]], k33=[p["k1"] / 10.0, p["k2"] / 10.0],
                            save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=26.0)
    rch = p["rch"] / 1000.0 / YEAR if rch_md is None else rch_md
    ii, jj = np.where(act)
    if iflowface:   # recharge enters through the top face of the cell (IFLOWFACE = -1)
        flopy.mf6.ModflowGwfrch(gwf, auxiliary=["IFLOWFACE"], maxbound=len(ii),
                                stress_period_data=[((0, int(i), int(j)), rch, -1) for i, j in zip(ii, jj)])
    else:
        flopy.mf6.ModflowGwfrch(gwf, maxbound=len(ii), stress_period_data=[((0, int(i), int(j)), rch) for i, j in zip(ii, jj)])
    riv = []
    for (i0, j0, stage) in g["riv"]:
        assert g["act0"][i0, j0]
        for a in range(rf):
            for b in range(rf):
                riv.append(((0, i0 * rf + a, j0 * rf + b), stage, p["criv"] / rf ** 2, stage - RIV_DEPTH))
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv)
    iw, jw = cell_of(g, *WELL_XY)
    io, jo = cell_of(g, *N2_XY)
    if rf == 1:
        assert (iw + 1, jw + 1) == (20, 43) and (io + 1, jo + 1) == (25, 36) and act[iw, jw] and act[io, jo]
    q = Q_LS * 86.4 if q_m3d is None else q_m3d
    if pumping:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((1, iw, jw), -q)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    if track and pumping:
        prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
        flopy.mf6.ModflowPrtdis(prt, nlay=2, nrow=nrow, ncol=ncol, delr=d, delc=d, top=TOP, botm=[BOT1, BOT2], idomain=idom)
        flopy.mf6.ModflowPrtmip(prt, porosity=POROSITY)
        rel = []
        for n, (x, y) in enumerate(g["pts"]):
            i, j = cell_of(g, x, y)
            rel.append((n, (0, i, j), float(x), float(y), zloc))
        flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(rel), packagedata=rel, perioddata={0: ["FIRST"]},
                                local_z=True, extend_tracking=extend, exit_solve_tolerance=exit_tol,
                                track_filerecord="prt.trk", trackcsv_filerecord="prt.trk.csv")
        flopy.mf6.ModflowPrtoc(prt, track_filerecord="prt_all.trk", trackcsv_filerecord="prt_all.trk.csv",
                               track_release=True, track_terminate=True)
        flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
        ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
        sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    h = flopy.utils.HeadFile(ws / "gwf.hds").get_data()
    out = dict(h_n2=float(h[1, io, jo]), h_well=float(h[1, iw, jw]), hmax_l1=float(h[0][act].max()),
               hmin_l1=float(h[0][act].min()))
    if track and pumping:
        t = np.genfromtxt(ws / "prt_all.trk.csv", delimiter=",", names=True)
        term = t[t["ireason"] == 3]
        assert len(term) == len(g["pts"]), (len(term), len(g["pts"]))
        # captured: the particle terminates inside the 50 m well cell (layer 2)
        x0, y0 = WELL_XY
        inwell = (np.abs(term["x"] - x0) <= D / 2 + 1e-6) & (np.abs(term["y"] - y0) <= D / 2 + 1e-6) & (term["ilay"] == 2)
        out.update(n_released=len(term), n_captured=int(inwell.sum()), frac=float(inwell.sum() / len(term)),
                   status={int(s): int((term["istatus"] == s).sum()) for s in np.unique(term["istatus"])},
                   n_status5=int((term["istatus"] == 5).sum()), tmax_capt=float(term["t"][inwell].max()) if inwell.any() else 0.0,
                   t_capt=[float(v) for v in term["t"][inwell]])
        cbc = flopy.utils.CellBudgetFile(ws / "gwf.cbc")
        out["riv_in"] = float(np.clip(cbc.get_data(text="RIV")[0]["q"], 0, None).sum())
        cbc.close()
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return out


def statistics(frac, dd) -> dict:
    frac, dd = np.asarray(frac, float), np.asarray(dd, float)
    return {"capture_mean": float(frac.mean()), "capture_p10": float(np.percentile(frac, 10)),
            "capture_p90": float(np.percentile(frac, 90)), "prob_capture_over_70pct": float((frac > 0.70).sum() / len(frac)),
            "drawdown_n2_mean_m": float(dd.mean()), "drawdown_n2_p95_m": float(np.percentile(dd, 95))}


def run_ensemble(refine: int = 1, **kw):
    g = geometry(refine)
    frac, dd, det = [], [], []
    for p in read_sets():
        r1 = simulate(p, g, **kw)
        kw0 = {k: v for k, v in kw.items() if k in ("rch_md", "newton")}
        r0 = simulate(p, g, pumping=False, track=False, **kw0)
        frac.append(r1["frac"]); dd.append(r0["h_n2"] - r1["h_n2"]); det.append(r1)
    return np.array(frac), np.array(dd), det


if __name__ == "__main__":
    t0 = time.time()
    g = geometry()
    print("active cells per layer", int(g["act"].sum()), "release points", len(g["pts"]), "river cells", len(g["riv"]))
    assert int(g["act"].sum()) == 1862 and len(g["pts"]) == 409 and len(g["riv"]) == 34     # counts stated in the request
    frac, dd, det = run_ensemble()
    ans = statistics(frac, dd)
    assert max(r["hmax_l1"] for r in det) < TOP and min(r["hmin_l1"] for r in det) > BOT1
    print("largest river loss to the aquifer m3/d", max(r["riv_in"] for r in det))
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    (HERE / "ensemble_results.json").write_text(json.dumps({"capture_fraction": [float(x) for x in frac],
                                                            "drawdown_n2_m": [float(x) for x in dd],
                                                            "status_counts": [r["status"] for r in det],
                                                            "tmax_captured_d": [r["tmax_capt"] for r in det]}, indent=1))
    print(json.dumps(ans, indent=1))
    print("capture", np.round(np.sort(frac), 3))
    print("drawdown", np.round(np.sort(dd), 3))
    print("runtime_s", round(time.time() - t0, 1))
