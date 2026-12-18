"""XSU09 reference: Sutter Flats, share of the landfill recharge that reaches a wellfield cell within the time-of-travel
limit, and groundwater discharge to the Sutter River, for the base case and all 16 corner combinations of four
uncertain parameters.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
The delivered flow model (inputs/XSU09/model, feet and days) is loaded with flopy, edited, and run together with a
PRT model in a temporary folder.
"""
from __future__ import annotations

import csv
import itertools
import json
import shutil
import tempfile
import time
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "XSU09"
YEAR = 365.25
TOT_YEARS = 25.0
IN_PER_YR = 1.0 / 12.0 / YEAR
BASE = dict(k_mult=1.0, recharge=12.0, porosity=0.26, ghb_head=296.0)
WELLFIELD = ("WF-1", "WF-2", "WF-3")
CFS = 86400.0


def read_ranges(correct_issue: bool = True):
    with open(INP / "parameter_ranges.csv") as f:
        rows = list(csv.DictReader(f))
    rng = {}
    for r in rows:
        lo, hi = float(r["low"]), float(r["high"])
        if r["parameter"] == "porosity":
            assert r["unit"] == "fraction" and lo == 22.0 and hi == 30.0
            if correct_issue:             # a porosity of 22 to 30 cannot be a fraction: the numbers are per cent
                lo, hi = lo / 100.0, hi / 100.0
        rng[r["parameter"]] = (lo, hi)
    assert list(rng) == ["k_mult", "recharge", "porosity", "ghb_head"]
    return rng


def read_points():
    with open(INP / "release_points.csv") as f:
        return [(float(r["x_ft"]), float(r["y_ft"])) for r in csv.DictReader(f)]


def simulate(p: dict, *, stop_weak: bool = True, drape_mode: str = "top_active", iflowface: bool = True, zloc: float = 1.0,
             tot_years: float = TOT_YEARS, in_per_yr: float = IN_PER_YR, exit_tol: float = 1e-7,
             keep: str | None = None) -> dict:
    ws = Path(keep) if keep else Path(tempfile.mkdtemp(prefix="xsu09_"))
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(str(ws))
    gwf = sim.get_model("sutter")
    dis = gwf.dis
    nlay, nrow, ncol = dis.nlay.get_data(), dis.nrow.get_data(), dis.ncol.get_data()
    d = float(dis.delr.array[0])
    idom = dis.idomain.array
    top, botm = dis.top.array, dis.botm.array
    # --- parameters
    gwf.npf.k = gwf.npf.k.array * p["k_mult"]
    gwf.npf.k33 = gwf.npf.k33.array * p["k_mult"]
    rch = gwf.get_package("RCH").recharge.get_data(0).copy()
    rch[:] = p["recharge"] * in_per_yr
    ghb = gwf.get_package("GHB").stress_period_data.get_data(0)
    ghb["bhead"] = p["ghb_head"]
    gwf.get_package("GHB").stress_period_data = {0: ghb}
    # recharge enters through the top face of the uppermost active cell (IFLOWFACE -1): list-based RCH replaces RCHA
    gwf.remove_package("RCH")
    cells = []
    for i in range(nrow):
        for j in range(ncol):
            if idom[1, i, j] == 1:
                l = 0 if idom[0, i, j] == 1 else 1
                cells.append(((l, i, j), float(rch[i, j]), -1) if iflowface else ((l, i, j), float(rch[i, j])))
    flopy.mf6.ModflowGwfrch(gwf, auxiliary=["IFLOWFACE"] if iflowface else None, maxbound=len(cells), stress_period_data=cells,
                            pname="RCH")
    sim.tdis.perioddata = [(tot_years * YEAR, 1, 1.0)]
    # --- particle tracking
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, length_units="FEET", nlay=nlay, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=botm, idomain=idom)
    flopy.mf6.ModflowPrtmip(prt, porosity=p["porosity"])
    pts = read_points()
    rel, n_in_till = [], 0
    for n, (x, y) in enumerate(pts):
        i, j = int((nrow * d - y) // d), int(x // d)
        assert idom[1, i, j] == 1
        if drape_mode == "top_active":
            l = 0 if idom[0, i, j] == 1 else 1
        else:                               # every point assigned to layer 1, also where layer 1 is inactive
            l = 0
        n_in_till += int(idom[0, i, j] == 0)
        rel.append((n, (l, i, j), x, y, zloc))
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(rel), packagedata=rel, perioddata={0: ["FIRST"]}, local_z=True,
                            stop_at_weak_sink=stop_weak or None, exit_solve_tolerance=exit_tol, pname="PRP")
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv", track_release=True, track_terminate=True,
                           track_weaksink=True)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="sutter", exgmnameb="prt", filename="sutter.gwfprt")
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, "\n".join(buf[-25:])
    wel = gwf.get_package("WEL").stress_period_data.get_data(0)
    wf = {tuple(r["cellid"]) for r in wel if r["boundname"].upper() in WELLFIELD}
    assert len(wf) == 3
    t = np.atleast_1d(np.genfromtxt(ws / "prt.trk.csv", delimiter=",", names=True))
    term = t[t["ireason"] == 3]

    def cell(rec):
        lay, rem = divmod(int(rec["icell"]) - 1, nrow * ncol)
        return (lay,) + divmod(rem, ncol)

    captured = sum(1 for r in term if cell(r) in wf and r["istatus"] != 10)
    n_status3 = int((term["istatus"] == 3).sum())
    status = {int(s): int((term["istatus"] == s).sum()) for s in np.unique(term["istatus"])}
    n_status5 = sum(1 for r in term if cell(r) in wf and r["istatus"] == 5)
    cbc = flopy.utils.CellBudgetFile(ws / "sutter.cbc")
    # two RIV packages write records with the same text "RIV"; the package name is the second name of the record header
    recs = cbc.get_data(text="RIV", paknam2="RIVER")
    assert len(recs) == 1 and len(recs[0]) == len(gwf.get_package("RIVER").stress_period_data.get_data(0))
    riv = -recs[0]["q"].sum() / CFS
    riv_all = -sum(a["q"].sum() for a in cbc.get_data(text="RIV")) / CFS
    riv_first = -cbc.get_data(text="RIV")[0]["q"].sum() / CFS
    welq = cbc.get_data(text="WEL")[0]
    h = flopy.utils.HeadFile(ws / "sutter.hds").get_data()
    cbc.close()
    out = dict(frac=captured / len(pts), n_points=len(pts), n_released=int((t["ireason"] == 0).sum()), n_terminated=len(term),
               n_captured=captured, n_captured_status5=n_status5, n_status3=n_status3, frac_status3=n_status3 / len(pts), status=status, n_points_over_till=n_in_till, river_cfs=float(riv), river_all_cfs=float(riv_all), river_first_cfs=float(riv_first),
               sat_l1_min=float((h[0] - botm[0])[idom[0] == 1].min()), dtw_min=float((top - h[0])[idom[0] == 1].min()),
               t_capt_max_yr=float(max([r["t"] for r in term if cell(r) in wf and r["istatus"] != 10], default=0.0) / YEAR))
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return out


def corners(rng):
    names = list(rng)
    for combo in itertools.product(*[(0, 1)] * len(names)):
        yield {n: rng[n][c] for n, c in zip(names, combo)}


def analyse(correct_issue: bool = True, river_key: str = "river_cfs", frac_key: str = "frac", **kw) -> tuple[dict, dict]:
    rng = read_ranges(correct_issue)
    base = dict(BASE)
    if not correct_issue:
        base["porosity"] = 26.0
    b = simulate(base, **kw)
    cs = [(c, simulate(c, **kw)) for c in corners(rng)]
    f = np.array([r[frac_key] for _, r in cs]); q = np.array([r[river_key] for _, r in cs])
    ans = {"capture_base": b[frac_key], "capture_worst": float(f.max()), "capture_best": float(f.min()),
           "capture_mean_corners": float(f.mean()), "river_discharge_base_cfs": b[river_key],
           "river_discharge_min_cfs": float(q.min())}
    return ans, dict(base=b, corners=[dict(par=c, **r) for c, r in cs])


if __name__ == "__main__":
    t0 = time.time()
    ans, det = analyse()
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    (HERE / "runs.json").write_text(json.dumps(det, indent=1))
    print(json.dumps(ans, indent=1))
    print("base", det["base"])
    for c in det["corners"]:
        print({k: v for k, v in c["par"].items()}, round(c["frac"], 3), round(c["river_cfs"], 3), c["status"], round(c["t_capt_max_yr"], 2))
    print("runtime_s", round(time.time() - t0, 1))
