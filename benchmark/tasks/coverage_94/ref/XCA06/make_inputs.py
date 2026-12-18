"""XCA06: build the delivered riverbank test-well model (inputs/XCA06/model/: MAW + SFR + time series + OBS), the
pumping record and the test observations (hidden true model + noise).   python make_inputs.py"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calib_util import MF6, run_mf6  # noqa: E402

INP = HERE.parents[1] / "inputs" / "XCA06"
LPS = 86.4
HALF = [6.2, 7.8, 9.8, 12.2, 15.3, 19.1, 23.8, 29.8, 37.3, 46.6, 58.2, 72.8, 91.0] + [100.0] * 8
WIDTHS = np.array(HALF[::-1] + [5.0] + HALF)            # 43 columns west->east and 43 rows north->south
N = len(WIDTHS)
IC, IR = 21, 14                                         # well column/row index (0-based centre), river row
TOP, B1, B2 = 102.0, 90.0, 70.0
K1, KV1, KV2, SS = 5.0, 1.0, 4.0, 1.0e-5
H_NORTH, H_SOUTH = 99.2, 100.0
INFLOW_LPS = 150.0
TRUE = {"k2": 60.0, "sy": 0.12, "rhk": 0.50}            # hidden
DELIVERED = {"k2": 40.0, "sy": 0.20, "rhk": 1.0}
SEED = 5601
SD_PIEZ, SD_WELL, SD_DEPL = 0.01, 0.05, 2.0
PLANNED_LPS = 40.0
# measured pumping record: hours since pump start, L/s (each rate holds until the next entry)
RECORD = [(0.0, 40.0), (26.5, 31.5), (30.0, 38.0), (48.0, 42.0), (72.0, 0.0)]
READ_H = [0.25, 0.5, 1, 2, 4, 8, 12, 24, 30, 36, 48, 60, 72, 72.5, 73, 74, 76, 80, 84, 96]
# piezometers: name -> (layer, row, col) 0-based
PIEZ = {"P1": (1, 18, 21), "P2": (1, 11, 21), "P3": (0, 21, 24), "P4": (1, 31, 21), "N1": (1, 30, 31)}
G1, G2 = 10, 34                                         # gauges at the downstream ends of these reaches (1-based)


def build(ws, k2, sy, rhk, ts_rows, ts_method, perioddata, drawdown_obs=True):
    sim = flopy.mf6.MFSimulation(sim_name="riverbank", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(perioddata), perioddata=perioddata, time_units="DAYS")
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-8, outer_maximum=200, inner_dvclose=1e-9,
                         rcloserecord=[1e-5, "STRICT"], inner_maximum=500, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="rb", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=N, ncol=N, delr=WIDTHS, delc=WIDTHS, top=TOP, botm=[B1, B2],
                            length_units="METERS")
    flopy.mf6.ModflowGwfic(gwf, strt=100.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=[K1, k2], k33=[KV1, KV2])
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0], ss=SS, sy=[sy, sy], steady_state={0: True}, transient={1: True})
    chd = []
    for k in range(2):
        chd += [((k, 0, j), H_NORTH) for j in range(N)] + [((k, N - 1, j), H_SOUTH) for j in range(N)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=0.0004)
    # river: one reach per column in row IR (layer 1), flowing east
    x = np.concatenate([[0.0], np.cumsum(WIDTHS)])
    pk, cd = [], []
    for j in range(N):
        rtp = 98.0 - 0.0005 * 0.5 * (x[j] + x[j + 1])
        ncon = (1 if j > 0 else 0) + (1 if j < N - 1 else 0)
        pk.append((j, (0, IR, j), float(WIDTHS[j]), 12.0, 0.0005, round(rtp, 4), 0.5, rhk, 0.03, ncon, 1.0, 0))
        cd.append([j] + ([j - 1] if j > 0 else []) + ([-(j + 1)] if j < N - 1 else []))
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=N, packagedata=pk, connectiondata=cd, time_conversion=86400.0,
                            length_conversion=1.0, perioddata={0: [(0, "INFLOW", INFLOW_LPS * LPS)]},
                            observations={"rb.sfr.obs.csv": [("G1", "DOWNSTREAM-FLOW", G1), ("G2", "DOWNSTREAM-FLOW", G2)]},
                            save_flows=True, budget_filerecord="rb.sfr.bud")
    maw = flopy.mf6.ModflowGwfmaw(gwf, boundnames=True, packagedata=[(0, 0.2, B2, 100.0, "THIEM", 1, "pw1")],
                                  connectiondata=[(0, 0, (1, IC, IC), B1, B2, 0.0, 0.0)],
                                  perioddata={0: [(0, "RATE", "pumprate")]},
                                  observations={"rb.maw.obs.csv": [("PW1", "HEAD", "pw1")]}, save_flows=True)
    maw.ts.initialize(filename="rb.maw.ts", timeseries=ts_rows, time_series_namerecord="pumprate",
                      interpolation_methodrecord=ts_method)
    typ = "DRAWDOWN" if drawdown_obs else "HEAD"
    flopy.mf6.ModflowUtlobs(gwf, continuous={"rb.obs.csv": [(n, typ, c) for n, c in PIEZ.items()]}, digits=12)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="rb.hds", budget_filerecord="rb.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim


DELIVERED_PERIODS = [(1.0, 1, 1.0), (3.0, 30, 1.2), (1.0, 20, 1.2)]
# planned schedule written by the previous modeller as ramp pairs with METHOD LINEAR
PLANNED_TS = [(0.0, 0.0), (1.0, 0.0), (1.0001, -PLANNED_LPS * LPS), (4.0, -PLANNED_LPS * LPS), (4.0001, 0.0), (6.0, 0.0)]


def main():
    INP.mkdir(parents=True, exist_ok=True)
    mdir = INP / "model"
    if mdir.exists():
        shutil.rmtree(mdir)
    sim = build(mdir, DELIVERED["k2"], DELIVERED["sy"], DELIVERED["rhk"], PLANNED_TS, "LINEAR", DELIVERED_PERIODS)
    sim.write_simulation(silent=True)
    run_mf6(mdir)
    for p in mdir.iterdir():
        if p.suffix in (".hds", ".cbc", ".bud", ".lst", ".csv", ".grb") or p.name == "mfsim.lst":
            p.unlink()
    with open(INP / "pumping_record.csv", "w") as f:
        f.write("time_h,rate_L_per_s\n")
        f.writelines(f"{t:g},{q:g}\n" for t, q in RECORD)
    with open(INP / "piezometers.csv", "w") as f:        # placeholder header so that model.load_inputs works
        f.write("time_h,P1_m,P2_m,P3_m,P4_m,PW1_m\n")
        f.writelines(f"{t:g},0,0,0,0,0\n" for t in READ_H)
    import model as M
    s = M.forward([TRUE["k2"], TRUE["sy"], TRUE["rhk"]], tag="truth")
    rng = np.random.default_rng(SEED)
    with open(INP / "piezometers.csv", "w") as f:
        f.write("time_h,P1_m,P2_m,P3_m,P4_m,PW1_m\n")
        for i, t in enumerate(READ_H):
            v = [s[n][i] + rng.normal(0, SD_PIEZ) for n in ("P1", "P2", "P3", "P4")] + [s["PW1"][i] + rng.normal(0, SD_WELL)]
            f.write(f"{t:g}," + ",".join(f"{x:.3f}" for x in v[:4]) + f",{v[4]:.2f}\n")
    depl = s["depletion_72h"] + rng.normal(0, SD_DEPL)
    print("true depletion at 72 h (L/s):", round(s["depletion_72h"], 3), "-> reported", round(depl, 1))
    for n in ("P1", "P2", "P3", "P4", "PW1"):
        print(n, np.round(s[n], 3))
    print("pre-test heads at piezometers", s["h0"], "gain G1->G2 pre-test L/s", s["gain0"])
    (HERE / "depletion_obs.txt").write_text(f"{depl:.1f}\n")
    print("files", sorted(p.name for p in mdir.iterdir()))


if __name__ == "__main__":
    main()
