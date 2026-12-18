"""HFW01 reference: two-day storm on a small catchment that drains to a reservoir.
UZF (land cells) -> rejected infiltration moved by MVR to the stream (SFR) reach in the same row, or to the
lake for rows 20-29; the last SFR reach discharges into the lake (MVR); the lake (LAK) spills over a weir.

Grid (prescribed): 2 layers, 30 rows x 20 cols, 100 m cells, x east 0-2000 m, y north 0-3000 m (row 1 north).
Land surface top = 30 + 0.004*y + 0.01*|x - 1050| at cell centres; layer 1 bottom 20 m, layer 2 bottom 0 m.
Layer 1 Kh 4, Kv 0.4 m/d, convertible, Sy 0.15; layer 2 Kh 10, Kv 1 m/d, confined; Ss 1e-5 1/m both.
Lake = layer-1 cells rows 21-26, cols 8-14 (1-based) removed from GWF; lake bottom 20 m; VERTICAL connections
to layer 2 below every lake cell, HORIZONTAL connections to active layer-1 neighbours (connlen 50 m,
width 100 m, full cell thickness).  Lakebed 0.5 m thick, K 0.02 m/d -> BEDLEAK 0.04 1/d.
Weir outlet: crest 31.0 m, width 6 m, to outside.  Lake rain = storm/background rate, evaporation 3 mm/d
(not during the storm).  Initial lake stage: from period 1 (steady state).
Stream: column 11 (x = 1050), rows 1-20, 20 reaches of 100 m, width 3 m, n 0.04, gradient 0.004, streambed top
= land surface - 1 m, 0.5 m thick, K 0.1 m/d, spring inflow 10 L/s at reach 1; reach 20 -> lake (MVR).
CHD 27.0 m in both layers in row 30, cols 9-13 (valley outlet).  All other edges no-flow.
Groundwater seepage: DRN at land surface in every other active layer-1 cell, C = 1000 m2/d (water leaves).
UZF on every active layer-1 cell except the CHD outlet cells: vks 0.05 m/d, thtr 0.05, thts 0.35, thti 0.12, eps 4, surfdep 0.5 m.
Periods: 1 steady state (background infiltration 0.5 mm/d); 2 storm 2 d (150 mm/d; 16 steps);
3 recession 28 d (background 0.5 mm/d; 56 steps).  SFR and LAK TIME_CONVERSION 86400.

Variants: storm_persists (no period-3 UZF block), sfr_no_timeconv, lak_no_timeconv, iconvert0
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
RUNROOT = Path(os.environ.get("FW_RUNROOT", "/opt/agentflopy/scratch/bench4_flow_runs"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

NR, NC, D = 30, 20, 100.0
B1, B2 = 20.0, 0.0
KH, KV = [4.0, 10.0], [0.4, 1.0]
SY, SS = 0.15, 1e-5
LAKE_ROWS, LAKE_COLS = range(20, 26), range(7, 14)
KLB, TLB = 0.02, 0.5
CREST, WWID = 31.0, 6.0
EVAP = 0.003
JS = 10
SFR_W, SFR_N, SFR_G, SFR_K, SFR_T = 3.0, 0.04, 0.004, 0.1, 0.5
QSPRING = 0.010 * 86400.0
CHD_H, CHD_COLS = 27.0, range(8, 13)
VKS, THTR, THTS, THTI, EPS, SURFDEP = 0.05, 0.05, 0.35, 0.12, 4.0, 0.5
FBG, FSTORM = 0.0005, 0.150
PER = [(1.0, 1, 1.0), (2.0, 16, 1.0), (28.0, 56, 1.0)]
DRN_C = 1000.0


def land():
    xc = (np.arange(NC) + 0.5) * D
    yc = NR * D - (np.arange(NR) + 0.5) * D
    X, Y = np.meshgrid(xc, yc)
    return 30.0 + 0.004 * Y + 0.01 * np.abs(X - 1050.0)


def run(variant="reference", sub=1):
    ws = RUNROOT / "HFW01" / f"{variant}_s{sub}"
    ws.mkdir(parents=True, exist_ok=True)
    top = land()
    lake = np.zeros((NR, NC), dtype=bool)
    for i in LAKE_ROWS:
        for j in LAKE_COLS:
            lake[i, j] = True
    sim = flopy.mf6.MFSimulation(sim_name="hfw01", sim_ws=str(ws), exe_name=MF6)
    per = [(p, n * sub, m) for (p, n, m) in PER]
    per[0] = PER[0]
    flopy.mf6.ModflowTdis(sim, nper=3, perioddata=per, time_units="days")
    ims = os.environ.get("HFW01_IMS", "moderate")
    flopy.mf6.ModflowIms(sim, complexity=ims, outer_dvclose=1e-5, inner_dvclose=1e-7,
                         outer_maximum=500, inner_maximum=300, print_option="SUMMARY",
                         linear_acceleration="bicgstab", backtracking_number=0 if ims == "complex" else None)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="hfw01", save_flows=True, newtonoptions="NEWTON UNDER_RELAXATION")
    idom = np.ones((2, NR, NC), dtype=int)
    idom[0][lake] = 0
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=NR, ncol=NC, delr=D, delc=D, top=top, botm=[B1, B2],
                            idomain=idom, length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=KH, k33=KV)
    iconv = [0, 0] if variant == "iconvert0" else [1, 0]
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconv, ss=SS, sy=SY, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfic(gwf, strt=31.0)
    chd = [[(k, NR - 1, j), CHD_H] for k in range(2) for j in CHD_COLS]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    # groundwater seepage at land surface leaves the catchment (drain at land surface)
    drn = [[(0, i, j), float(top[i, j]), DRN_C] for i in range(NR) for j in range(NC)
           if not lake[i, j] and not (i == NR - 1 and j in CHD_COLS)]
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=drn, pname="drn")

    # --- SFR
    pkd, cnd = [], []
    nre = 20
    for n in range(nre):
        ncon = (n > 0) + (n < nre - 1)
        pkd.append([n, (0, n, JS), D, SFR_W, SFR_G, top[n, JS] - 1.0, SFR_T, SFR_K, SFR_N, ncon, 1.0, 0])
        c = [n]
        if n > 0:
            c.append(n - 1)
        if n < nre - 1:
            c.append(-(n + 1))
        cnd.append(c)
    flopy.mf6.ModflowGwfsfr(gwf, pname="sfr", nreaches=nre, packagedata=pkd, connectiondata=cnd, mover=True,
                            perioddata={0: [[0, "inflow", QSPRING]]},
                            time_conversion=None if variant == "sfr_no_timeconv" else 86400.0,
                            budget_filerecord="hfw01.sfr.cbc", save_flows=True)

    # --- LAK
    conn = []
    for i in range(NR):
        for j in range(NC):
            if not lake[i, j]:
                continue
            conn.append([(1, i, j), "VERTICAL", 0.0, 0.0])
            for di, dj in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                ii, jj = i + di, j + dj
                if 0 <= ii < NR and 0 <= jj < NC and not lake[ii, jj]:
                    conn.append([(0, ii, jj), "HORIZONTAL", D / 2, D])
    bl = KLB / TLB
    cd = [[0, n, c[0], c[1], bl, B1 if c[1] == "HORIZONTAL" else 0.0,
           float(top[c[0][1], c[0][2]]) if c[1] == "HORIZONTAL" else 0.0, c[2], c[3]] for n, c in enumerate(conn)]
    lakper = {0: [[0, "rainfall", FBG], [0, "evaporation", EVAP]],
              1: [[0, "rainfall", FSTORM], [0, "evaporation", 0.0]],
              2: [[0, "rainfall", FBG], [0, "evaporation", EVAP]]}
    flopy.mf6.ModflowGwflak(gwf, pname="lak", nlakes=1, noutlets=1, packagedata=[[0, 31.2, len(cd)]],
                            connectiondata=cd, outlets=[[0, 0, -1, "WEIR", CREST, WWID, 0.0, 0.0]],
                            perioddata=lakper, mover=True,
                            time_conversion=None if variant == "lak_no_timeconv" else 86400.0,
                            stage_filerecord="hfw01.lak.stg", budget_filerecord="hfw01.lak.cbc", save_flows=True)

    # --- UZF
    ucells = [(0, i, j) for i in range(NR) for j in range(NC)
              if not lake[i, j] and not (i == NR - 1 and j in CHD_COLS)]
    upd = [[n, c, 1, -1, SURFDEP, VKS, THTR, THTS, THTI, EPS] for n, c in enumerate(ucells)]
    row = lambda f: [[n, f, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] for n in range(len(ucells))]
    uper = {0: row(FBG), 1: row(FSTORM)}
    if variant != "storm_persists":
        uper[2] = row(FBG)
    flopy.mf6.ModflowGwfuzf(gwf, pname="uzf", nuzfcells=len(ucells), ntrailwaves=15, nwavesets=80,
                            packagedata=upd, perioddata=uper, mover=True,
                            budget_filerecord="hfw01.uzf.cbc", save_flows=True)

    # --- MVR: UZF rejected infiltration -> SFR reach in the same row (rows 1-20) or the lake (rows 21-30);
    #          SFR reach 20 -> lake
    mvr = []
    for n, (_, i, j) in enumerate(ucells):
        if i < nre:
            mvr.append(["uzf", n, "sfr", i, "FACTOR", 1.0])
        else:
            mvr.append(["uzf", n, "lak", 0, "FACTOR", 1.0])
    mvr.append(["sfr", nre - 1, "lak", 0, "FACTOR", 1.0])
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=len(mvr), maxpackages=3, packages=[["uzf"], ["sfr"], ["lak"]],
                            perioddata={0: mvr}, budget_filerecord="hfw01.mvr.cbc")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="hfw01.hds", budget_filerecord="hfw01.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"MF6 failed {variant}"
    stg = flopy.utils.HeadFile(str(ws / "hfw01.lak.stg"), text="STAGE")
    times = np.array(stg.get_times())
    st = np.array([float(stg.get_data(totim=t).ravel()[0]) for t in times])
    lb = flopy.utils.CellBudgetFile(str(ws / "hfw01.lak.cbc"))
    ext = np.array([-float(r["q"].sum()) for r in lb.get_data(text="EXT-OUTFLOW")])
    dt = np.diff(np.concatenate([[0.0], times]))
    tr = times > 1.0 + 1e-9                      # transient part (after the 1-day steady period)
    h = gwf.output.head().get_data(totim=times[0])
    above = float((h[0][~lake] - top[~lake]).max())
    gb = flopy.utils.CellBudgetFile(str(ws / "hfw01.cbc"))
    drn = np.array([-float(r["q"].sum()) for r in gb.get_data(text="DRN")])
    res = {"peak_lake_stage_m": float(st[tr].max()), "t_peak_d": float(times[tr][np.argmax(st[tr])] - 1.0),
           "lake_stage_30d_m": float(st[-1]), "weir_outflow_30d_m3": float(np.sum(ext[tr] * dt[tr])),
           "stage_ss": float(st[0]), "weir_ss_m3_per_d": float(ext[0]), "max_wt_above_land_ss": above,
           "drn_seepage_total_m3": float(np.sum(drn * dt)), "drn_max_rate": float(drn.max())}
    for f in list(ws.glob("*.hds")) + list(ws.glob("*.cbc")) + list(ws.glob("*.stg")):
        f.unlink()
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    ap.add_argument("--sub", type=int, default=1)
    a = ap.parse_args()
    res = run(a.variant, a.sub)
    print(json.dumps(res, indent=1))
    if a.variant == "reference" and a.sub == 1:
        (HERE / "answer.json").write_text(json.dumps(
            {k: res[k] for k in ("peak_lake_stage_m", "lake_stage_30d_m", "weir_outflow_30d_m3")}, indent=1))
