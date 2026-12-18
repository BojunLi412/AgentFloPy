"""HCA04: build the delivered Mill Creek model (inputs/HCA04/model/, text files only), the zone map and the
observations (heads, seepage run) from the hidden true model + noise.   python make_inputs.py"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calib_util import MF6, read_obs, run_mf6, workspace  # noqa: E402

INP = HERE.parents[1] / "inputs" / "HCA04"
NROW, NCOL, DX = 40, 60, 100.0
XORIGIN, YORIGIN = 482000.0, 5361000.0
LPS = 86.4
TRUE = {"k1": 42.0, "k2": 9.0, "rhk": 0.30}                 # hidden
DELIVERED = {"k1": 30.0, "k2": 12.0, "rhk": 1.0}            # the previous modeller's uncalibrated estimates
INFLOW_MEAN_LPS, INFLOW_RUN_LPS = 180.0, 62.0               # mean annual inflow (in the model); seepage-run day
RECH_MM_YR = 180.0
SUPPLY = [((0, 9, 27), 15.0), ((0, 27, 31), 10.0)]          # existing supply wells (cell, L/s)
STATION_REACH = {"S2": 15, "S3": 30, "S4": 45}              # 1-based reach whose downstream end is the station
SEED = 5401
SD_HEAD, SD_FLOW_REL_TRUE = 0.10, 0.04


def geometry():
    rows = np.arange(NROW)
    axis = 30 + 4.0 * np.sin(rows / 9.0)
    half = 11.0 + 3.0 * np.cos(rows / 13.0)
    idomain = np.zeros((NROW, NCOL), dtype=int)
    for i in rows:
        for j in range(NCOL):
            if abs(j - axis[i]) <= half[i]:
                idomain[i, j] = 1
    # creek path through face-adjacent cells, north to south
    target = np.round(axis + 3.0 * np.sin(rows / 3.5 + 0.6)).astype(int)
    path = [(0, int(target[0]))]
    for i in range(1, NROW):
        j = path[-1][1]
        while j != target[i]:
            j += 1 if target[i] > j else -1
            path.append((i - 1, j))
        path.append((i, j))
    assert all(idomain[c] == 1 for c in path) and len(set(path)) == len(path)
    s = (rows[:, None] + 0.5) * DX * np.ones((1, NCOL))
    xcreek = np.array([target[i] for i in rows])[:, None]
    top = 142.0 - 0.004 * s + 0.003 * DX * np.abs(np.arange(NCOL)[None, :] - xcreek)
    botm = 142.0 - 0.004 * s - 35.0
    zone = np.where(rows[:, None] + 0.3 * (np.arange(NCOL)[None, :] - 30) < 18, 1, 2) * idomain
    return idomain, path, top, botm, zone


def build(ws, k1, k2, rhk, inflow_lps, tight=False, new_well=None):
    idomain, path, top, botm, zone = geometry()
    sim = flopy.mf6.MFSimulation(sim_name="millcreek", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    if tight:
        flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, outer_maximum=500, inner_dvclose=1e-10,
                             rcloserecord=[1e-8, "STRICT"], inner_maximum=300, linear_acceleration="BICGSTAB")
    else:   # loose settings "for quick screening runs"
        flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=0.02, outer_maximum=50, inner_dvclose=0.01,
                             rcloserecord=50.0, inner_maximum=100, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="mc", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW, ncol=NCOL, delr=DX, delc=DX, top=np.round(top, 2),
                            botm=np.round(botm, 2), idomain=idomain, xorigin=XORIGIN, yorigin=YORIGIN,
                            length_units="METERS")
    flopy.mf6.ModflowGwfic(gwf, strt=np.round(top - 2.0, 2))
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=np.where(zone == 1, k1, np.where(zone == 2, k2, 1.0)))
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RECH_MM_YR / 1000.0 / 365.25)
    ghb = [((0, 0, j), 141.5, 100.0, "north") for j in range(NCOL) if idomain[0, j] == 1]
    ghb += [((0, NROW - 1, j), 124.0, 300.0, "south") for j in range(NCOL) if idomain[NROW - 1, j] == 1]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, boundnames=True, save_flows=True)
    wel = [(c, -q * LPS, f"supply{i + 1}") for i, (c, q) in enumerate(SUPPLY)]
    if new_well:
        wel.append((new_well[0], -new_well[1] * LPS, "irr1"))
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, boundnames=True, save_flows=True)
    n = len(path)
    pk, cd = [], []
    for i, (r, c) in enumerate(path):
        rtp = 140.4 - 0.0027 * (DX * i + 50.0)
        ncon = (1 if i > 0 else 0) + (1 if i < n - 1 else 0)
        pk.append((i, (0, r, c), DX, 6.0, 0.0027, round(rtp, 3), 0.5, rhk, 0.035, ncon, 1.0, 0))
        con = [i] + ([i - 1] if i > 0 else []) + ([-(i + 1)] if i < n - 1 else [])
        cd.append(con)
    st = dict(STATION_REACH, S5=n)
    obs = {"mc.sfr.obs.csv": [(name, "DOWNSTREAM-FLOW", reach) for name, reach in st.items()]}
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=n, packagedata=pk, connectiondata=cd, time_conversion=86400.0,
                            length_conversion=1.0, perioddata={0: [(0, "INFLOW", inflow_lps * LPS)]},
                            observations=obs, save_flows=True, budget_filerecord="mc.sfr.bud",
                            maximum_iterations=200)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="mc.hds", budget_filerecord="mc.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim, gwf, st


# observation wells (0-based row, col) and the planned irrigation well
OBS_CELLS = [(3, 24), (5, 38), (9, 21), (12, 34), (14, 40), (17, 24), (20, 28), (23, 37), (26, 22), (29, 33),
             (33, 21), (36, 30)]
NEW_WELL = ((0, 21, 37), 25.0)


def xy_of(r, c, fx=0.5, fy=0.5):
    return XORIGIN + (c + fx) * DX, YORIGIN + (NROW - 1 - r + fy) * DX


def main():
    idomain, path, top, botm, zone = geometry()
    assert all(idomain[c] == 1 for c in OBS_CELLS) and idomain[NEW_WELL[0][1:]] == 1
    assert not set(OBS_CELLS) & set(path)
    # truth run on the seepage-run day
    ws = workspace("truth", HERE)
    sim, gwf, st = build(ws, TRUE["k1"], TRUE["k2"], TRUE["rhk"], INFLOW_RUN_LPS, tight=True)
    sim.write_simulation(silent=True)
    run_mf6(ws)
    h = flopy.utils.HeadFile(ws / "mc.hds").get_data()[0]
    q = read_obs(ws / "mc.sfr.obs.csv")
    rng = np.random.default_rng(SEED)
    INP.mkdir(parents=True, exist_ok=True)
    with open(INP / "heads.csv", "w") as f:
        f.write("well,x_m,y_m,head_m\n")
        for i, (r, c) in enumerate(OBS_CELLS):
            x, y = xy_of(r, c, *rng.uniform(0.15, 0.85, 2))
            f.write(f"MC-{i + 1:02d},{x:.1f},{y:.1f},{h[r, c] + rng.normal(0, SD_HEAD):.2f}\n")
    with open(INP / "seepage_run.csv", "w") as f:
        f.write("station,reach,position,flow_L_per_s\n")
        f.write(f"S1,1,upstream end,{INFLOW_RUN_LPS:.1f}\n")
        for name, reach in st.items():
            qt = -q[name][0] / LPS
            f.write(f"{name},{reach},downstream end,{qt * (1 + rng.normal(0, SD_FLOW_REL_TRUE)):.1f}\n")
    np.savetxt(INP / "k_zones.csv", zone, fmt="%d", delimiter=",")
    # delivered model: mean-flow inflow, uncalibrated parameters, loose solver settings
    mdir = INP / "model"
    if mdir.exists():
        shutil.rmtree(mdir)
    sim, gwf, st = build(mdir, DELIVERED["k1"], DELIVERED["k2"], DELIVERED["rhk"], INFLOW_MEAN_LPS, tight=False)
    sim.write_simulation(silent=True)
    run_mf6(mdir)                                   # it must run as delivered
    for p in mdir.iterdir():                        # keep text input only
        if p.suffix in (".hds", ".cbc", ".bud", ".lst", ".csv", ".grb") or p.name == "mfsim.lst":
            p.unlink()
    print("active cells", int(idomain.sum()), "reaches", len(path), "zone1", int((zone == 1).sum()), "zone2", int((zone == 2).sum()))
    print("true station flows L/s", {k: round(-q[k][0] / LPS, 2) for k in st})
    print("true heads", [round(float(h[c]), 2) for c in OBS_CELLS])
    sfrb = flopy.utils.CellBudgetFile(ws / "mc.cbc", precision="double").get_data(text="SFR")[0]["q"]
    print("reach leakage to aquifer (m3/d, + = creek loses):", np.round(sfrb, 0).astype(int).tolist())
    print("head at creek cells minus bed top", np.round([h[c] - (140.4 - 0.0027 * (DX * i + 50)) for i, c in enumerate(path)], 2).tolist())
    print("max head minus land surface (must be < 0):", float(np.where(idomain == 1, h - top, -99).max()))
    print("files", sorted(p.name for p in mdir.iterdir()))


if __name__ == "__main__":
    main()
