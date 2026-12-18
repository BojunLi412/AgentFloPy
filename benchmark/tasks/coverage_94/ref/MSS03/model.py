"""MSS03 reference (benchmark 5, special_sites).

Valley aquifer in three layers (water-table sand, silt, gravel), uniform recharge, a brook along the east edge (fixed
head in the top layer) and one supply well in the gravel.  Steady GWF model + PRT model in the same simulation
(GWF-PRT exchange).  One particle is released at the water table at the centre of every top-layer cell that is not a
brook cell; a release point belongs to the well (or to the brook) if its particle terminates in the well cell (or in a
brook cell); the travel time is the time until the particle enters that cell.

MF6 specifics the answer depends on: the recharge package carries the auxiliary variable IFLOWFACE = -1, so that PRT
puts the recharge on the top face of the cells (otherwise it is an internal source and a particle at the water table
never moves down); the release package uses EXTEND_TRACKING, so that particles are followed beyond the end of the
(one-day) steady-state time step.

    solve(variant=None, ws=None) -> dict of answers (+ diagnostics under keys starting with "_")
Run as a script: writes answer.json and prints the wall time.  Model units: metres and days."""
import sys, json, time
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, REF, scratch, run_mf6  # noqa: E402

TID = "MSS03"
KEYS = ["median_travel_time_well_yr", "median_travel_time_brook_yr", "travel_time_site_a_yr"]
YEAR = 365.25                                        # days per year (stated in the text)

# ---- what the text states ------------------------------------------------------------------------------------
P = dict(
    Lx=2400.0, Ly=1600.0, dx=50.0,                   # model area [m], cell size [m]
    top=60.0, botm=[40.0, 35.0, 15.0],               # model top and layer bottoms [m]: sand | silt | gravel
    kh=[2.0, 0.05, 40.0], kv=[0.2, 0.005, 4.0],      # [m/d]
    por=[0.30, 0.40, 0.25],
    rech_mm_yr=250.0,
    brook_stage=50.0,                                # fixed head in the top-layer cells of the easternmost column [m]
    well_xy=(1225.0, 825.0), q_well_m3h=40.0,        # supply well in the gravel
    site_a=(425.0, 1175.0),                          # named release point
)


def build_and_run(v, p, ws):
    rf = v.get("refine", 1)
    dx = p["dx"] / rf
    ncol, nrow = int(round(p["Lx"] / dx)), int(round(p["Ly"] / dx))
    # vertical refinement (verification only): explicit list of (layer bottom, unit) with unit 0 sand, 1 silt, 2 gravel
    layering = v.get("layering") or [(p["botm"][0], 0), (p["botm"][1], 1), (p["botm"][2], 2)]
    botm = [float(b) for b, u in layering]; lay_of = [u for b, u in layering]
    nlay = len(botm)
    if rf == 1 and not v.get("layering"):
        assert (nlay, nrow, ncol) == (3, 32, 48)
    xc = (np.arange(ncol) + 0.5) * dx
    yc = p["Ly"] - (np.arange(nrow) + 0.5) * dx
    rech = p["rech_mm_yr"] / 1000.0 / YEAR * v.get("rech_factor", 1.0)        # m/d
    qwell = -p["q_well_m3h"] * 24.0 * v.get("q_factor", 1.0)                   # m3/d
    newton = bool(v.get("newton"))

    sim = flopy.mf6.MFSimulation(sim_name=TID.lower(), sim_ws=str(ws), exe_name=str(MF6))
    perlen = v.get("perlen_d", 1.0)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(perlen, v.get("nstp", 1), 1.0)])
    if v.get("ims_kwargs") is not None:
        ims = flopy.mf6.ModflowIms(sim, **v["ims_kwargs"])
    elif v.get("ims_default"):
        ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE" if newton else "SIMPLE")
    else:
        ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE" if newton else "SIMPLE", outer_dvclose=1e-8,
                                   inner_dvclose=1e-9, rcloserecord=[1e-8, "STRICT"], outer_maximum=500,
                                   inner_maximum=300, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON" if newton else None)
    flopy.mf6.ModflowGwfdis(gwf, length_units="meters", nlay=nlay, nrow=nrow, ncol=ncol, delr=dx, delc=dx,
                            top=p["top"], botm=botm)
    flopy.mf6.ModflowGwfic(gwf, strt=p["brook_stage"] + 5.0)
    icell = [1 if lay_of[k] == 0 else 0 for k in range(nlay)]
    if v.get("confined_top"):
        icell = [0] * nlay
    npf_kw = dict(icelltype=icell, k=[p["kh"][lay_of[k]] for k in range(nlay)],
                  k33=[p["kv"][lay_of[k]] for k in range(nlay)], save_saturation=True, save_specific_discharge=True)
    if v.get("cvoptions"):
        npf_kw["cvoptions"] = v["cvoptions"]
    flopy.mf6.ModflowGwfnpf(gwf, **npf_kw)
    # recharge on the top face of the top cells (IFLOWFACE = -1 tells PRT which face the water crosses)
    if v.get("iflowface", True):
        flopy.mf6.ModflowGwfrch(gwf, auxiliary=["IFLOWFACE"], pname="rch",
                                stress_period_data=[((0, i, j), rech, -1) for i in range(nrow) for j in range(ncol)])
    else:
        flopy.mf6.ModflowGwfrch(gwf, pname="rch",
                                stress_period_data=[((0, i, j), rech) for i in range(nrow) for j in range(ncol)])
    # brook: fixed head in the top layer, easternmost column
    jb = ncol - rf
    brook = [(0, i, j) for i in range(nrow) for j in range(jb, ncol)]
    if v.get("brook_iflowface"):                     # alternative: the brook takes its water through the top face
        flopy.mf6.ModflowGwfchd(gwf, auxiliary=["IFLOWFACE"], pname="brook",
                                stress_period_data=[(c, p["brook_stage"], -1) for c in brook])
    else:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[(c, p["brook_stage"]) for c in brook], pname="brook")
    # well in the gravel (all sub-layers of the gravel share the rate)
    xw, yw = p["well_xy"]
    jw, iw = int(xw // dx), int((p["Ly"] - yw) // dx)
    assert abs(xc[jw] - xw) < 1e-6 and abs(yc[iw] - yw) < 1e-6
    kgrav = [k for k in range(nlay) if lay_of[k] == 2]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((k, iw, jw), qwell / len(kgrav)) for k in kgrav], pname="well")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])

    # ---- particle tracking model
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, length_units="meters", nlay=nlay, nrow=nrow, ncol=ncol, delr=dx, delc=dx,
                            top=p["top"], botm=botm)
    flopy.mf6.ModflowPrtmip(prt, porosity=[p["por"][lay_of[k]] * v.get("por_factor", 1.0) for k in range(nlay)])
    # release points: centres of the 50 m top-layer cells that are not brook cells, at the water table (local z = 1)
    n0c, n0r = int(round(p["Lx"] / p["dx"])), int(round(p["Ly"] / p["dx"]))
    rel = []
    for i0 in range(n0r):
        for j0 in range(n0c - 1):
            x = (j0 + 0.5) * p["dx"]; y = p["Ly"] - (i0 + 0.5) * p["dx"]
            rel.append((x, y, int((p["Ly"] - y) // dx), int(x // dx)))
    if rf == 1:
        assert len(rel) == 32 * 47 == 1504
    zrel = v.get("zrel_local", 1.0)
    pdata = [(n, (0, i, j), x, y, zrel) for n, (x, y, i, j) in enumerate(rel)]
    prp_kw = dict(nreleasepts=len(pdata), packagedata=pdata, perioddata={0: ["FIRST"]}, local_z=True,
                  exit_solve_tolerance=1e-5, pname="prp")
    if v.get("release_abs_z_above_water_table"):     # alternative: absolute z just below the model top
        prp_kw["packagedata"] = [(n, (0, i, j), x, y, p["top"] - 0.01) for n, (x, y, i, j) in enumerate(rel)]
        prp_kw["local_z"] = False
    if v.get("extend", True):
        prp_kw["extend_tracking"] = True
    if v.get("stop_at_weak_sink"):
        prp_kw["stop_at_weak_sink"] = True
    flopy.mf6.ModflowPrtprp(prt, **prp_kw)
    flopy.mf6.ModflowPrtoc(prt, track_filerecord=["prt.trk"], trackcsv_filerecord=["prt.trk.csv"],
                           track_release=True, track_terminate=True, track_exit=True)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt", filename="gwfprt.exg")
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename="prt.ems")
    sim.register_solution_package(ems, [prt.name])
    sim.write_simulation(silent=True)
    rt = run_mf6(ws)
    geo = dict(dx=dx, nlay=nlay, nrow=nrow, ncol=ncol, botm=botm, lay_of=lay_of, well=(kgrav, iw, jw), jb=jb,
               rel=rel, rech=rech, qwell=qwell, rf=rf)
    return rt, geo


def read_tracks(ws, geo):
    """Per release point: the ordered list of track events (time [d], cell (layer, row, col), reason, status).
    PRT writes an exit event (reason 1) with the cell that is left; the cell entered at that moment is the cell of the
    next event of the same particle."""
    import csv
    ncol = geo["ncol"]; ncpl = geo["nrow"] * ncol
    ev = {}
    with open(ws / "prt.trk.csv") as f:
        for r in csv.DictReader(f):
            icell = int(r["icell"]) - 1
            k = int(r["ilay"]) - 1
            i, j = divmod(icell % ncpl, ncol)
            assert icell // ncpl in (0, k)             # icell is either the cell number in the layer or the node number
            ev.setdefault(int(r["irpt"]) - 1, []).append((float(r["t"]), (k, i, j), int(r["ireason"]), int(r["istatus"])))
    return ev


def solve(variant=None, ws=None):
    v = dict(variant or {})
    p = dict(P); p.update(v.get("params", {}))
    ws = Path(ws) if ws else scratch(TID, "ref")
    rt, geo = build_and_run(v, p, ws)
    ev = read_tracks(ws, geo)
    kgrav, iw, jw = geo["well"]
    in_well = lambda c: c[0] in kgrav and c[1] == iw and c[2] == jw
    in_brook = lambda c: geo["lay_of"][c[0]] == 0 and c[2] >= geo["jb"]
    nrel = len(geo["rel"])
    t_well, t_brook, other, status = [], [], [], {}
    tterm_well, tterm_brook = [], []
    tt = np.full(nrel, np.nan); dest = np.zeros(nrel, int)       # 1 well, 2 brook, 0 neither
    for n in range(nrel):
        e = sorted(ev.get(n, []), key=lambda x: (x[0], x[2] == 3))
        term = [x for x in e if x[2] == 3]
        if not term:
            other.append(n); continue
        t_end, c_end, _, st = term[-1]
        t0 = e[0][0]
        status[st] = status.get(st, 0) + 1
        feat = in_well if in_well(c_end) else in_brook if in_brook(c_end) else None
        if feat is None or st == 10:                  # ended elsewhere, or cut off by the end of the simulation
            other.append(n); continue
        # time of first entry into the well cell(s) / a brook cell: 0 if released inside, else the time of the exit
        # event after which the particle is in such a cell
        tin = None
        if feat(e[0][1]):
            tin = t0
        else:
            for a_, b_ in zip(e[:-1], e[1:]):
                if a_[2] == 1 and feat(b_[1]):
                    tin = a_[0]; break
        assert tin is not None
        if feat is in_well:
            t_well.append((tin - t0) / YEAR); dest[n] = 1; tterm_well.append((t_end - t0) / YEAR)
        else:
            t_brook.append((tin - t0) / YEAR); dest[n] = 2; tterm_brook.append((t_end - t0) / YEAR)
        tt[n] = (tin - t0) / YEAR
    # named release point A
    xa, ya = p["site_a"]
    na = [n for n, (x, y, i, j) in enumerate(geo["rel"]) if abs(x - xa) < 1e-6 and abs(y - ya) < 1e-6]
    assert len(na) == 1
    h = flopy.utils.HeadFile(str(ws / "gwf.hds")).get_data()
    lst = (ws / "gwf.lst").read_text()
    pd = float(lst[lst.rfind("PERCENT DISCREPANCY"):].split("=")[1].split()[0])
    cbc = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
    qb = cbc.get_data(text="CHD")[0]["q"]
    out = {
        "median_travel_time_well_yr": float(np.median(t_well)) if t_well else None,
        "median_travel_time_brook_yr": float(np.median(t_brook)) if t_brook else None,
        "travel_time_site_a_yr": float(tt[na[0]]) if np.isfinite(tt[na[0]]) else None,
        "_median_by_termination_time_well_brook": [float(np.median(tterm_well)) if tterm_well else None,
                                                   float(np.median(tterm_brook)) if tterm_brook else None],
        "_n_release": nrel, "_n_well": len(t_well), "_n_brook": len(t_brook), "_n_other": len(other),
        "_status_counts": status, "_site_a_destination": {1: "well", 2: "brook", 0: "neither"}[int(dest[na[0]])],
        "_tt_well_min_max": [float(min(t_well)), float(max(t_well))] if t_well else None,
        "_tt_brook_min_max": [float(min(t_brook)), float(max(t_brook))] if t_brook else None,
        "_tt_all_pct_10_50_90": [float(x) for x in np.nanpercentile(tt, [10, 50, 90])] if np.isfinite(tt).any() else None,
        "_head_min_max_top_layer": [float(h[0].min()), float(h[0].max())],
        "_head_min_max_gravel": [float(h[-1].min()), float(h[-1].max())],
        "_min_sat_thickness_top": float((np.minimum(h[0], p["top"]) - geo["botm"][0]).min()),
        "_brook_outflow_m3d": float(-qb.sum()), "_well_m3d": -geo["qwell"],
        "_recharge_m3d": geo["rech"] * p["Lx"] * p["Ly"], "_budget_pct": pd, "_mf6_s": rt,
    }
    if v.get("return_arrays"):
        out["_tt"] = tt; out["_dest"] = dest; out["_ws"] = str(ws); out["_geo"] = geo
    return out


if __name__ == "__main__":
    t0 = time.time()
    a = solve()
    ans = {k: a[k] for k in KEYS}
    assert a["_n_other"] == 0 and a["_n_well"] + a["_n_brook"] == 1504 and a["_status_counts"] == {5: 1504}
    assert a["_head_min_max_top_layer"][1] < P["top"]             # water table below the model top everywhere
    # every particle stops the moment it enters its end cell (strong sinks): entry time = termination time
    assert a["_median_by_termination_time_well_brook"] == [a[KEYS[0]], a[KEYS[1]]]
    (REF / TID / "answer.json").write_text(json.dumps(ans, indent=1))
    print(json.dumps(a, indent=1))
    print("wall time s:", round(time.time() - t0, 1))
