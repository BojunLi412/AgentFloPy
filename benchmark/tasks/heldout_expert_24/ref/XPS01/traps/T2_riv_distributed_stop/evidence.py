"""Minimal evidence: a gaining river cell with underflow beneath it.
- RIV with no IFLOWFACE: the river outflow is a distributed sink, PRT flags the cell as a weak sink; with
  STOP_AT_WEAK_SINK every particle entering the cell stops (status 3), without it every particle passes through.
- RIV with IFLOWFACE=-1: the river outflow is on the top face; shallow particles leave through the river bed
  (status 2) and deep particles pass beneath the river.
Model: 1 layer x 1 row x 5 columns, CHD west (h=10) and east (h=9), river in column 3 (stage 9.4).
Two particles: shallow (z=9.0) and deep (z=1.0), released in column 1.
Run: python evidence.py -> evidence_output.txt
"""
import os
import shutil

import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))


def run(tag, face, stop):
    ws = os.path.join(HERE, "ev_" + tag)
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, pname="ims", filename="gwf.ims")
    sim.register_solution_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=5, delr=50.0, delc=50.0, top=10.0, botm=[0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=9.5)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 10.0], [(0, 0, 4), 9.0]])
    rec = [(0, 0, 2), 9.4, 50.0, 8.0] + ([-1] if face else [])
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[rec], **({"auxiliary": ["IFLOWFACE"]} if face else {}))
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=1, nrow=1, ncol=5, delr=50.0, delc=50.0, top=10.0, botm=[0.0])
    flopy.mf6.ModflowPrtmip(prt, porosity=0.25)
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=2, packagedata=[[0, (0, 0, 1), 60.0, 25.0, 9.0],
                                                            [1, (0, 0, 1), 60.0, 25.0, 1.0]],
                            extend_tracking=True, stop_at_weak_sink=stop)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="trk.csv", track_release=True, track_terminate=True)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt", filename="ev.gwfprt")
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "trk.csv"))
    return df[df.ireason == 3][["irpt", "istatus", "icell", "t", "x", "z"]]


if __name__ == "__main__":
    lines = []
    for tag, face, stop in [("distributed_stop", False, True), ("distributed_pass", False, False),
                            ("topface_stop", True, True), ("topface_pass", True, False)]:
        lines.append(f"--- {tag} (IFLOWFACE=-1 on RIV: {face}, STOP_AT_WEAK_SINK: {stop}); termination records:")
        lines.append(run(tag, face, stop).to_string(index=False))
    lines.append("Result: distributed river -> both particles stop in the river cell (icell 3, status 3) or both pass "
                 "to the east CHD (icell 5); top-face river -> shallow particle exits the river bed (status 2), deep "
                 "particle passes beneath, independent of STOP_AT_WEAK_SINK.")
    txt = "\n".join(lines)
    print(txt)
    with open(os.path.join(HERE, "evidence_output.txt"), "w") as f:
        f.write(txt + "\n")
