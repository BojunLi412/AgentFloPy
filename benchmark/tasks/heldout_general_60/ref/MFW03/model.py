"""MFW03 reference: flow-through kettle lake (LAK) with a weir outlet in a two-layer outwash aquifer.

Grid (prescribed): 2 layers, 60 x 60 cells of 50 m.  Layer 1 40-22 m, layer 2 22-0 m, Kh 25 m/d, Kv 2.5 m/d.
Lake = layer-1 cells whose centres lie within 450 m of (1500, 1500) -> removed from GWF (IDOMAIN 0);
lake bottom 22 m.  Lake-aquifer connections: VERTICAL to the layer-2 cell under every lake cell, HORIZONTAL
to every active layer-1 cell sharing a face with a lake cell (connlen 25 m, width 50 m, full cell thickness).
Lakebed sediment 2 m thick, K 0.2 m/d -> BEDLEAK 0.1 1/d on all connections.
CHD: west edge 37 m, east edge 33 m (both layers).  Recharge 300 mm/yr on land cells.
Lake: rain 850 mm/yr, evaporation 1100 mm/yr, creek inflow 50 L/s; sharp-crested weir, crest 35.20 m,
width 4 m, discharging out of the model; TIME_CONVERSION 86400 (model in days).

Variants: vertical_only (no horizontal connections), no_timeconv (weir without TIME_CONVERSION),
          bedleak_is_K (BEDLEAK = 0.2 instead of 0.2/2)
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

N, D = 60, 50.0
TOPS = [40.0, 28.0, 18.0, 0.0]
KH, KV = 25.0, 2.5
RLAKE, RDEEP, XC, YC = 450.0, 300.0, 1500.0, 1500.0
KBV, TBV = 0.003, 1.5     # organic silt on the lake floor (vertical connections)
KBH, TBH = 0.05, 0.5      # sandy sediment on the lake sides (horizontal connections)
HW, HE = 37.0, 33.0
RCH = 0.300 / 365.0
RAIN, EVAP = 0.850 / 365.0, 1.100 / 365.0
QCREEK = 0.020 * 86400.0
CREST, WWID = 35.20, 4.0


def lake_mask():
    """(nlay, N, N) bool: True where the cell is lake.  Layer 1 within RLAKE, layer 2 within RDEEP."""
    xc = (np.arange(N) + 0.5) * D
    yc = N * D - (np.arange(N) + 0.5) * D
    X, Y = np.meshgrid(xc, yc)
    r2 = (X - XC) ** 2 + (Y - YC) ** 2
    m = np.zeros((3, N, N), dtype=bool)
    m[0] = r2 <= RLAKE ** 2
    m[1] = r2 <= RDEEP ** 2
    return m


def run(variant="reference", strt_lake=35.3):
    ws = RUNROOT / "MFW03" / variant
    ws.mkdir(parents=True, exist_ok=True)
    lm = lake_mask()
    sim = flopy.mf6.MFSimulation(sim_name="mfw03", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-7, inner_dvclose=1e-9,
                         outer_maximum=500, inner_maximum=300)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="mfw03", save_flows=True)
    idom = np.ones((3, N, N), dtype=int)
    idom[lm] = 0
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=N, ncol=N, delr=D, delc=D, top=TOPS[0], botm=TOPS[1:],
                            idomain=idom, length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=KH, k33=KV)
    flopy.mf6.ModflowGwfic(gwf, strt=35.0)
    chd = []
    for k in range(3):
        for i in range(N):
            chd.append([(k, i, 0), HW])
            chd.append([(k, i, N - 1), HE])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    rch = [[(0, i, j), RCH] for i in range(N) for j in range(N) if not lm[0, i, j]]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch)
    if variant == "bedleak_is_K":
        blv, blh = KBV, KBH
    else:
        blv, blh = KBV / TBV, KBH / TBH
    conn = []
    for k in range(2):
        for i in range(N):
            for j in range(N):
                if not lm[k, i, j]:
                    continue
                if not lm[k + 1, i, j]:          # lake bottom in this layer -> vertical link to the cell below
                    conn.append([(k + 1, i, j), "VERTICAL", 0.0, 0.0, TOPS[k + 1], TOPS[k + 1]])
                if variant == "vertical_only":
                    continue
                for di, dj in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                    ii, jj = i + di, j + dj
                    if 0 <= ii < N and 0 <= jj < N and not lm[k, ii, jj]:
                        conn.append([(k, ii, jj), "HORIZONTAL", D / 2, D, TOPS[k + 1], TOPS[k]])
    cd = [[0, n, c[0], c[1], blv if c[1] == "VERTICAL" else blh, c[4], c[5], c[2], c[3]]
          for n, c in enumerate(conn)]
    tconv = None if variant == "no_timeconv" else 86400.0
    lak = flopy.mf6.ModflowGwflak(gwf, nlakes=1, noutlets=1, packagedata=[[0, strt_lake, len(cd)]],
                                  connectiondata=cd,
                                  outlets=[[0, 0, -1, "WEIR", CREST, WWID, 0.0, 0.0]],
                                  perioddata={0: [[0, "rainfall", RAIN], [0, "evaporation", EVAP],
                                                  [0, "inflow", QCREEK]]},
                                  time_conversion=tconv, length_conversion=1.0,
                                  stage_filerecord="mfw03.lak.stg", budget_filerecord="mfw03.lak.cbc",
                                  save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="mfw03.hds", budget_filerecord="mfw03.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"MF6 failed {variant}"
    stg = float(flopy.utils.HeadFile(str(ws / "mfw03.lak.stg"), text="STAGE").get_data().ravel()[0])
    lb = flopy.utils.CellBudgetFile(str(ws / "mfw03.lak.cbc"))
    def tot(name):
        return float(lb.get_data(text=name)[-1]["q"].sum())
    gw = lb.get_data(text="GWF")[-1]
    res = {"lake_stage_m": stg, "outlet_m3_per_d": -tot("EXT-OUTFLOW"),
           "gw_net_into_lake_m3_per_d": tot("GWF"), "rain": tot("RAINFALL"), "evap": tot("EVAPORATION"),
           "inflow": tot("EXT-INFLOW"), "nconn": len(cd), "nlakecells": int(lm[0].sum()), "ndeep": int(lm[1].sum()),
           "gw_in": float(gw["q"][gw["q"] > 0].sum()), "gw_out": float(gw["q"][gw["q"] < 0].sum())}
    for f in list(ws.glob("*.hds")) + list(ws.glob("*.cbc")) + list(ws.glob("*.stg")):
        f.unlink()
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="reference")
    a = ap.parse_args()
    res = run(a.variant)
    print(json.dumps(res, indent=1))
    if a.variant == "reference":
        (HERE / "answer.json").write_text(json.dumps(
            {"lake_stage_m": res["lake_stage_m"], "outlet_discharge_L_per_s": res["outlet_m3_per_d"] / 86.4,
             "net_groundwater_inflow_to_lake_m3_per_d": res["gw_net_into_lake_m3_per_d"]}, indent=1))
