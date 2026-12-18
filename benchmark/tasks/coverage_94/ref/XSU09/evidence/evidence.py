"""Minimal evidence for the weak-sink trap and one mf6_behavior trap of XSU09 (the IFLOWFACE evidence model is in
ref/HSU04/evidence, the trap run 02 shows it on this model).
A. Weak sink: a strip with uniform flow and a small well. With the PRT default the particle passes the well cell and
   ends at the outflow boundary; with STOP_AT_WEAK_SINK it ends in the well cell with istatus 3.
B. Two RIV packages: the cell-by-cell budget file holds two records with the same text 'RIV'; the package name is the
   second package name of the record header (paknam2 in flopy)."""
import json
import shutil
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent


def run(stop):
    ws = tempfile.mkdtemp(prefix="ev_")
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0e5, 1, 1.0)])
    ims = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10, filename="g.ims")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="g", save_flows=True)
    sim.register_ims_package(ims, ["g"])
    kw = dict(nlay=1, nrow=1, ncol=20, delr=100.0, delc=100.0, top=50.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **kw)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=50.0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=60.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 62.0)])
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[((0, 0, 19), 58.0, 5000.0, 50.0)], pname="RIVER", filename="g.riv")
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[((0, 0, 15), 58.5, 20.0, 50.0)], pname="CREEK", filename="g.creek")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, 0, 10), -100.0)])       # through-flow is about 500 m3/d
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="g.hds", budget_filerecord="g.cbc", saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="p")
    flopy.mf6.ModflowPrtdis(prt, **kw)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.25)
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=1, packagedata=[(0, (0, 0, 2), 250.0, 50.0, 25.0)], perioddata={0: ["FIRST"]},
                            stop_at_weak_sink=stop or None, exit_solve_tolerance=1e-7)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="p.trk.csv", track_terminate=True)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="g", exgmnameb="p")
    ems = flopy.mf6.ModflowEms(sim, filename="p.ems"); sim.register_solution_package(ems, ["p"])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    t = np.atleast_1d(np.genfromtxt(ws + "/p.trk.csv", delimiter=",", names=True))[-1]
    cb = flopy.utils.CellBudgetFile(ws + "/g.cbc")
    recs = [(str(h["text"]).strip(), str(h["paknam2"]).strip()) for h in cb.headers.to_records() if "RIV" in str(h["text"])]
    first = float(cb.get_data(text="RIV")[0]["q"].sum())
    river = float(cb.get_data(text="RIV", paknam2="RIVER")[0]["q"].sum())
    shutil.rmtree(ws, ignore_errors=True)
    return {"istatus": int(t["istatus"]), "column_of_termination": int(t["x"] // 100) + 1}, recs, first, river


if __name__ == "__main__":
    a, recs, first, river = run(False)
    b, _, _, _ = run(True)
    out = {"A_default_pass_through": a, "A_stop_at_weak_sink": b, "A_well_cell_column": 11,
           "B_budget_records_with_text_RIV": recs, "B_flow_of_first_RIV_record_m3d": first, "B_flow_of_package_RIVER_m3d": river}
    (HERE / "evidence.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
