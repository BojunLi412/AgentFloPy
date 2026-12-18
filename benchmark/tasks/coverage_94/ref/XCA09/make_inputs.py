"""XCA09: build the delivered Brandt levee model of the 2019 flood (inputs/XCA09/model/: RIV with stage time series
and auxiliary multiplier, STO with STORAGECOEFFICIENT, OBS with DIGITS 4), the 2023 flood record, the piezometer
hydrographs (hidden true model + noise) and the design flood.   python make_inputs.py"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

import flopy
import numpy as np
from scipy.ndimage import gaussian_filter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calib_util import MF6, run_mf6  # noqa: E402

INP = HERE.parents[1] / "inputs" / "XCA09"
NROW, NCOL = 20, 40
DELR = np.array([10.0] * 10 + [20.0] * 10 + [40.0] * 10 + [80.0] * 10)
DELC = 50.0
TOP, BOT = 28.0, 13.0
GAUGE_ZERO = 26.35                       # m a.s.l.
H_EAST, C_EAST = 29.0, 400.0             # GHB at the landward edge
DITCH_COL, DITCH_ELEV, DITCH_COND = 7, 29.4, 60.0     # 0-based column of the seepage ditch (DRN)
RBOT = 24.0
PZ = {"PZ1": (9, 3), "PZ2": (10, 17), "PZ3": (9, 27)}  # 0-based row, col
TRUE = {"leak": 0.12, "ss": 8.0e-5}       # riverbed leakance 1/d, specific storage 1/m  -- hidden
DELIVERED = {"leak": 0.05, "ss": 1.0e-5}
SEED_K, SEED_NOISE = 5901, 5902
SD = {"PZ1": 0.01, "PZ2": 0.01, "PZ3": 0.03}


def k_field():
    rng = np.random.default_rng(SEED_K)
    w = gaussian_filter(rng.normal(size=(NROW + 20, NCOL + 20)), sigma=(3.0, 4.0))[10:-10, 10:-10]
    w = (w - w.mean()) / w.std()
    return np.round(25.0 * np.exp(0.35 * w), 1)


def bed_area():
    """River bed area in each river cell (m2): 50 m reach x channel width varying between 24 and 36 m."""
    i = np.arange(NROW)
    return np.round(DELC * (30.0 + 6.0 * np.sin(i / 3.0)), 0)


def hydrograph(days, peak, tpeak, bump=0.0):
    """Stage (m a.s.l.) every 2 hours: base 28.80 m, one main flood wave, optional second smaller wave."""
    t = np.arange(0.0, days * 24.0 + 0.1, 2.0) / 24.0
    g = (t / tpeak) ** 3 * np.exp(3.0 * (1.0 - t / tpeak))
    s = 28.80 + peak * g
    if bump:
        tb = np.maximum(t - 11.0, 0.0)
        s = s + bump * (tb / 3.0) ** 2 * np.exp(2.0 * (1.0 - tb / 3.0))
    return t * 24.0, s


def stage_cm(s):
    return np.round((s - GAUGE_ZERO) * 100.0).astype(int)


def build(ws, leak, ss, ts_rows, flood_days, digits=4):
    sim = flopy.mf6.MFSimulation(sim_name="brandt", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (float(flood_days), int(flood_days * 12), 1.0)],
                          time_units="DAYS")
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, outer_maximum=100, inner_dvclose=1e-10,
                         rcloserecord=[1e-7, "STRICT"], inner_maximum=300, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="lv", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC, top=TOP, botm=BOT,
                            length_units="METERS")
    flopy.mf6.ModflowGwfic(gwf, strt=29.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k_field())
    # storage entered as storage coefficient S = Ss x 15 m (option STORAGECOEFFICIENT)
    flopy.mf6.ModflowGwfsto(gwf, storagecoefficient=True, iconvert=0, ss=ss * (TOP - BOT),
                            steady_state={0: True}, transient={1: True})
    area = bed_area()
    riv = [((0, i, 0), "stage", float(area[i]), RBOT, leak, "river") for i in range(NROW)]
    r = flopy.mf6.ModflowGwfriv(gwf, auxiliary=["leak"], auxmultname="leak", boundnames=True, save_flows=True,
                                stress_period_data=riv,
                                observations={"lv.riv.obs.csv": [("river", "RIV", "river")]})
    r.ts.initialize(filename="lv.riv.ts", timeseries=ts_rows, time_series_namerecord="stage",
                    interpolation_methodrecord="LINEAR")
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[((0, i, NCOL - 1), H_EAST, C_EAST) for i in range(NROW)])
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=[((0, i, DITCH_COL), DITCH_ELEV, DITCH_COND, "ditch") for i in range(NROW)],
                            boundnames=True, save_flows=True,
                            observations={"lv.drn.obs.csv": [("ditch", "DRN", "ditch")]})
    kw = {"digits": digits} if digits else {}
    flopy.mf6.ModflowUtlobs(gwf, continuous={"lv.obs.csv": [(n, "HEAD", (0, r_, c_)) for n, (r_, c_) in PZ.items()]}, **kw)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="lv.hds", budget_filerecord="lv.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim


def main():
    INP.mkdir(parents=True, exist_ok=True)
    mdir = INP / "model"
    if mdir.exists():
        shutil.rmtree(mdir)
    # delivered model: the 2019 flood (20 days), stage series in m a.s.l., model time = 1 day steady + flood
    th, s19 = hydrograph(20, 2.2, 5.0)
    rows19 = [(0.0, float(s19[0]))] + [(1.0 + t / 24.0, float(round(v, 2))) for t, v in zip(th, s19)]
    sim = build(mdir, DELIVERED["leak"], DELIVERED["ss"], rows19, 20)
    sim.write_simulation(silent=True)
    run_mf6(mdir)
    for p in mdir.iterdir():
        if p.suffix in (".hds", ".cbc", ".lst", ".csv", ".grb") or p.name == "mfsim.lst":
            p.unlink()
    # 2023 flood record (30 days) and the design flood (20 days), both in cm above gauge zero every 2 hours
    th23, s23 = hydrograph(30, 2.8, 6.0, bump=0.7)
    with open(INP / "river_stage_2023.csv", "w") as f:
        f.write("time_h,stage_cm\n")
        f.writelines(f"{t:g},{c}\n" for t, c in zip(th23, stage_cm(s23)))
    thd, sd_ = hydrograph(20, 3.5, 5.0)
    with open(INP / "design_flood.csv", "w") as f:
        f.write("time_h,stage_cm\n")
        f.writelines(f"{t:g},{c}\n" for t, c in zip(thd, stage_cm(sd_)))
    times = np.arange(6.0, 30 * 24.0 + 0.1, 6.0)                 # piezometer readings every 6 hours
    with open(INP / "piezometers_2023.csv", "w") as f:           # placeholder for the truth run
        f.write("time_h,PZ1_m,PZ2_m,PZ3_m\n")
        f.writelines(f"{t:g},0,0,0\n" for t in times)
    import model as M
    s = M.forward([TRUE["leak"], TRUE["ss"]], tag="truth")
    rng = np.random.default_rng(SEED_NOISE)
    with open(INP / "piezometers_2023.csv", "w") as f:
        f.write("time_h,PZ1_m,PZ2_m,PZ3_m\n")
        for i, t in enumerate(times):
            f.write(f"{t:g}," + ",".join(f"{s[n][i] + rng.normal(0, SD[n]):.3f}" for n in PZ) + "\n")
    print("2023 stage range m", s23.min(), s23.max(), "design", sd_.max())
    for n in PZ:
        print(n, "pre-flood", round(float(s[n + "_0"]), 3), "max", round(float(s[n].max()), 3), "end", round(float(s[n][-1]), 3))
    print("max ditch flow L/s", s["ditch_max_Lps"], "max cumulative river inflow m3", s["cum_riv_max"])
    print("files", sorted(p.name for p in mdir.iterdir()))


if __name__ == "__main__":
    main()
