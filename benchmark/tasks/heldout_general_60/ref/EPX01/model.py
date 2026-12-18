"""EPX01 reference: retarded particle travel time to a pumping well (steady radial flow, PRT).

Primary model: GWF (steady) + PRT in one simulation (GWF6-PRT6 exchange), EXTEND_TRACKING.
Run:  python model.py            -> answer.json
      python model.py --verify   -> verification (grid refinement + closed form)
      python model.py --traps    -> trap runs in traps/
"""
import json, math, os, sys
import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
# MF6 run folders live outside the project tree (scratch); only small json results are kept in HERE
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))


def trap_out(name, res):
    d = os.path.join(HERE, "traps", name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "trap_answer.json"), "w") as f:
        json.dump(res, f, indent=1)

# ---- problem data (SI, model units m and d) ----
L = 2010.0            # square domain side (m)
TOP, BOT = 40.0, 22.0  # confined sandstone, b = 18 m
K = 2.5e-4 * 86400.0   # 2.5e-4 m/s -> m/d
H_BND = 55.0           # fixed head on the outer boundary (m)
Q = 12.0e-3 * 86400.0  # 12 L/s -> m3/d
N = 0.20               # effective porosity
RHO_B = 1.75           # g/cm3 = kg/L
KD = 0.12              # L/kg
R = 1.0 + RHO_B * KD / N
XW, YW = 1005.0, 1005.0
XR, YR = 1155.0, 1005.0


def build_run(ws, d=10.0, extend=True, kd_factor=1.0, perlen=1.0):
    ncell = int(round(L / d))
    sim = flopy.mf6.MFSimulation(sim_name="epx01", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-9, inner_dvclose=1e-10,
                               inner_maximum=500, outer_maximum=50)
    sim.register_ims_package(ims, ["gwf"])
    dis = flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=ncell, ncol=ncell, delr=d, delc=d, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K)
    flopy.mf6.ModflowGwfic(gwf, strt=H_BND)
    edge = set()
    for i in range(ncell):
        for j in (0, ncell - 1):
            edge.add((i, j)); edge.add((j, i))
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, j), H_BND] for (i, j) in sorted(edge)])
    # well cell: contains (XW, YW); rows counted from the north edge
    jw = int(XW // d); iw = int((L - YW) // d)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, iw, jw), -Q]])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=1, nrow=ncell, ncol=ncell, delr=d, delc=d, top=TOP, botm=BOT)
    rf = 1.0 + RHO_B * KD * kd_factor / N
    flopy.mf6.ModflowPrtmip(prt, porosity=N, retfactor=rf)
    jr = int(XR // d); ir = int((L - YR) // d)
    kw = {"extend_tracking": True} if extend else {}
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=1, packagedata=[(0, (0, ir, jr), XR, YR, 0.5 * (TOP + BOT))],
                            perioddata={0: ["FIRST"]}, **kw)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv", track_filerecord="prt.trk")
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    df = pd.read_csv(os.path.join(ws, "prt.trk.csv"))
    term = df[df.ireason == 3].iloc[-1]
    well_node = iw * ncell + jw + 1
    return {"travel_time_d": float(term.t - term.trelease), "status": int(term.istatus),
            "end_cell": int(term.icell), "well_cell": well_node, "x_end": float(term.x)}


def closed_form(rface):
    b = TOP - BOT
    r0 = XR - XW
    return R * math.pi * N * b * (r0 ** 2 - rface ** 2) / Q


if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {}
        for d in (10.0, 10.0 / 3.0):
            res = build_run(os.path.join(WORK, f"verify_d{d:.2f}"), d=d)
            res["closed_form_d"] = closed_form(d / 2)
            out[f"d={d}"] = res
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        tr = os.path.join(WORK, "traps")
        res = build_run(os.path.join(tr, "no_extend_tracking"), d=10.0 / 3.0, extend=False)
        trap_out("no_extend_tracking", res)
        print(res)
    else:
        d = 10.0 / 3.0  # converged grid (10 m grid differs by -0.9 %, see verify.json)
        res = build_run(os.path.join(WORK, "primary"), d=d)
        print(res, "closed form", closed_form(d / 2), "R", R)
        json.dump({"travel_time_d": res["travel_time_d"]}, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
