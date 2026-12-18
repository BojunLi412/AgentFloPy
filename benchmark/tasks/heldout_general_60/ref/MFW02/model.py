"""MFW02 reference: steady stream depletion by a pumping well; SFR stream crossing the grid obliquely,
lake on the east side as GHB (lakebed leakance x cell area).

Grid (prescribed): 1 layer, 80 rows x 60 cols, 50 m cells, x east / y north from the SW corner.
Stream: straight line (700, 4000) -> (1900, 0); reaches = the cells the line passes through, reach length =
length of line inside the cell, streambed top linearly interpolated at the reach midpoint (23 m at the north
edge -> 19 m at the south edge), gradient 4/L, width 6 m, n 0.035, streambed K 0.5 m/d, thickness 1 m,
upstream inflow 0.8 m3/s.  Lake: the 6 easternmost columns (x > 2700 m), GHB stage 18 m,
C = (0.05 m/d / 0.5 m) * 2500 m2.  Recharge 250 mm/yr on non-lake cells.  Well 35 L/s at (2275, 1825).

Variants:  no_timeconv   SFR without TIME_CONVERSION (Manning evaluated as if time unit = s)
           cell_rlen     reach length = cell width (50 m) for every reach
           ghb_leakance  GHB conductance = leakance (1/d) without multiplying by the cell area
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import flopy
from shapely.geometry import LineString
from flopy.utils.gridintersect import GridIntersect

HERE = Path(__file__).resolve().parent
RUNROOT = Path(os.environ.get("FW_RUNROOT", "/opt/agentflopy/scratch/bench4_flow_runs"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

NROW, NCOL, D = 80, 60, 50.0
TOP, BOT = 30.0, 0.0
K = 20.0
RCH = 0.250 / 365.0
P0, P1 = (230.0, 4000.0), (2150.0, 0.0)
Z0, Z1 = 23.0, 19.0
WID, MANN, KBED, TBED = 6.0, 0.035, 0.05, 1.0
QIN = 0.8 * 86400.0
LAKE_STAGE, KLB, TLB = 18.0, 0.05, 0.5
NLAKECOL = 6
QW = 35.0e-3 * 86400.0
WELL_XY = (2275.0, 1825.0)


def reaches(mg, variant):
    line = LineString([P0, P1])
    L = line.length
    gi = GridIntersect(mg)
    res = gi.intersect(line, geo_dataframe=False)
    recs = []
    for r in res:
        geom = r["ixshapes"]
        if geom.length <= 1e-9:
            continue
        mid = geom.interpolate(0.5, normalized=True)
        s = line.project(mid)              # distance from the upstream end
        recs.append((s, r["cellids"], geom.length))
    recs.sort(key=lambda t: t[0])
    out = []
    for s, cid, ln in recs:
        z = Z0 + (Z1 - Z0) * s / L
        rlen = D if variant == "cell_rlen" else ln
        out.append(((0, int(cid[0]), int(cid[1])), rlen, z))
    return out, L


def run(variant="reference", pumping=True):
    tag = f"{variant}_{'pump' if pumping else 'nopump'}"
    ws = RUNROOT / "MFW02" / tag
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="mfw02", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=500, inner_maximum=300)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="mfw02", save_flows=True, newtonoptions="NEWTON UNDER_RELAXATION")
    dis = flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=TOP, botm=BOT,
                                  length_units="meters")
    mg = gwf.modelgrid
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=K)
    flopy.mf6.ModflowGwfic(gwf, strt=20.0)
    lakecells = [(0, i, j) for i in range(NROW) for j in range(NCOL - NLAKECOL, NCOL)]
    cond = KLB / TLB * (D * D)
    if variant == "ghb_leakance":
        cond = KLB / TLB
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[c, LAKE_STAGE, cond] for c in lakecells])
    rch = [[(0, i, j), RCH] for i in range(NROW) for j in range(NCOL - NLAKECOL)]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch)
    if pumping:
        i, j = mg.intersect(*WELL_XY)
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, i, j), -QW]])
    rr, L = reaches(mg, variant)
    nr = len(rr)
    grd = (Z0 - Z1) / L
    pkd, cnd = [], []
    for n, (cid, rlen, z) in enumerate(rr):
        ncon = (1 if n == 0 else 2) if n < nr - 1 else 1
        pkd.append([n, cid, rlen, WID, grd, z, TBED, KBED, MANN, ncon if nr > 1 else 0, 1.0, 0])
        c = [n]
        if n > 0:
            c.append(n - 1)
        if n < nr - 1:
            c.append(-(n + 1))
        cnd.append(c)
    for n in range(nr):
        pkd[n][9] = len(cnd[n]) - 1
    tconv = None if variant == "no_timeconv" else 86400.0
    sfr = flopy.mf6.ModflowGwfsfr(gwf, nreaches=nr, packagedata=pkd, connectiondata=cnd,
                                  perioddata={0: [[0, "inflow", QIN]]}, length_conversion=1.0,
                                  time_conversion=tconv, budget_filerecord="mfw02.sfr.cbc",
                                  stage_filerecord="mfw02.sfr.stg", save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="mfw02.hds", budget_filerecord="mfw02.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"MF6 failed {tag}"
    sb = flopy.utils.CellBudgetFile(str(ws / "mfw02.sfr.cbc"))
    ext = sb.get_data(text="EXT-OUTFLOW")[-1]
    qout = -float(ext["q"].sum())
    gw = sb.get_data(text="GWF")[-1]
    stg = flopy.utils.HeadFile(str(ws / "mfw02.sfr.stg"), text="STAGE").get_data().ravel()
    h = gwf.output.head().get_data()[0]
    res = {"q_gauge_m3_per_d": qout, "sfr_gw_net_m3_per_d": float(gw["q"].sum()), "nreach": nr,
           "stage_mid": float(stg[nr // 2]), "depth_mid": float(stg[nr // 2] - rr[nr // 2][2]),
           "h_min": float(h.min()), "h_max": float(h.max()), "Lstream": L,
           "sum_rlen": float(sum(r[1] for r in rr))}
    for f in list(ws.glob("*.hds")) + list(ws.glob("*.cbc")) + list(ws.glob("*.stg")):
        f.unlink()
    return res


def answer(variant="reference"):
    a = run(variant, True)
    b = run(variant, False)
    return {"q_gauge_with_pumping_m3_per_s": a["q_gauge_m3_per_d"] / 86400.0,
            "stream_gain_with_pumping_L_per_s": a["sfr_gw_net_m3_per_d"] / 86.4,
            "streamflow_depletion_L_per_s": (b["q_gauge_m3_per_d"] - a["q_gauge_m3_per_d"]) / 86.4,
            "_pump": a, "_nopump": b}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    a = ap.parse_args()
    res = answer(a.variant)
    print(json.dumps(res, indent=1))
    if a.variant == "reference":
        (HERE / "answer.json").write_text(json.dumps(
            {k: res[k] for k in ("q_gauge_with_pumping_m3_per_s", "stream_gain_with_pumping_L_per_s",
                                 "streamflow_depletion_L_per_s")}, indent=1))
