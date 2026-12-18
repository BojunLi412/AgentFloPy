"""XCA07: build the delivered Hartwell depot flow + transport model (inputs/XCA07/model/; benzene treated as a
conservative solute) and the monitoring data (hidden true model with sorption and decay + noise).
Planted data problem: one sampling round is listed twice.   python make_inputs.py"""
from __future__ import annotations

import datetime as dt
import shutil
import sys
from pathlib import Path

import flopy
import numpy as np
from scipy.ndimage import gaussian_filter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calib_util import MF6, run_mf6  # noqa: E402

INP = HERE.parents[1] / "inputs" / "XCA07"
NROW, NCOL, DX = 30, 100, 5.0
TOP, BOT = 20.0, 10.0
H_W, H_E = 22.0, 20.0
POR, ALH, ATH = 0.28, 4.0, 0.4
C_SRC = 12000.0                                   # ug/L
SRC_CELLS = [(0, 13, 10), (0, 14, 10), (0, 15, 10)]
WELLS = {"MW-1": (14, 18), "MW-2": (15, 30), "MW-3": (14, 46), "MW-4": (15, 62), "MW-5": (20, 38)}   # 0-based row, col
T0 = dt.date(2010, 1, 1)
T_END = (dt.date(2024, 1, 1) - T0).days            # 5113 d
NSTP = 168
TRUE = {"kd": 0.25, "half_life": 3.2}              # L/kg, yr  -- hidden
SEED_K, SEED_NOISE = 5701, 5702
SD_LOG10 = 0.06
DL = 5.0
ROUNDS = [dt.date(2011, 5, 17), dt.date(2012, 5, 15), dt.date(2013, 5, 14), dt.date(2014, 5, 20), dt.date(2015, 5, 19),
          dt.date(2016, 5, 17), dt.date(2017, 5, 9), dt.date(2018, 5, 15), dt.date(2019, 5, 14), dt.date(2020, 5, 19),
          dt.date(2021, 5, 18), dt.date(2022, 5, 17), dt.date(2023, 5, 16)]
DUPLICATED_ROUND = dt.date(2021, 5, 18)            # listed twice in the file (set after looking at the residuals)


def k_field():
    rng = np.random.default_rng(SEED_K)
    w = gaussian_filter(rng.normal(size=(NROW + 30, NCOL + 60)), sigma=(2.0, 6.0))[15:-15, 30:-30]
    w = (w - w.mean()) / w.std()
    return np.round(12.0 * np.exp(0.4 * w), 2)


def build(ws):
    sim = flopy.mf6.MFSimulation(sim_name="hartwell", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(float(T_END), NSTP, 1.0)], time_units="DAYS",
                          start_date_time="2010-01-01")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="flow", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, inner_dvclose=1e-10,
                                rcloserecord=[1e-8, "STRICT"], linear_acceleration="BICGSTAB", filename="flow.ims")
    sim.register_ims_package(imsf, ["flow"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW, ncol=NCOL, delr=DX, delc=DX, top=TOP, botm=BOT, length_units="METERS")
    flopy.mf6.ModflowGwfic(gwf, strt=21.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k_field(), save_specific_discharge=True)
    chd = [((0, i, 0), H_W) for i in range(NROW)] + [((0, i, NCOL - 1), H_E) for i in range(NROW)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="flow.hds", budget_filerecord="flow.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="benz", save_flows=True)
    # closure 1e-4 ug/L against concentrations up to 12,000 ug/L (tighter values can stall with the TVD scheme)
    imsc = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-4, inner_dvclose=1e-5,
                                rcloserecord=[1e-4, "STRICT"], outer_maximum=300, inner_maximum=200,
                                linear_acceleration="BICGSTAB", filename="benz.ims")
    sim.register_ims_package(imsc, ["benz"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=NROW, ncol=NCOL, delr=DX, delc=DX, top=TOP, botm=BOT, length_units="METERS")
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=ALH, ath1=ATH)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[(c, C_SRC, "source") for c in SRC_CELLS], boundnames=True,
                            save_flows=True)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowUtlobs(gwt, continuous={"benz.obs.csv": [(n.replace("-", ""), "CONCENTRATION", (0, r, c))
                                                              for n, (r, c) in WELLS.items()]}, digits=10,
                            filename="benz.obs")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="benz.ucn", budget_filerecord="benz.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="flow", exgmnameb="benz")
    return sim


def main():
    INP.mkdir(parents=True, exist_ok=True)
    mdir = INP / "model"
    if mdir.exists():
        shutil.rmtree(mdir)
    sim = build(mdir)
    sim.write_simulation(silent=True)
    run_mf6(mdir)
    for p in mdir.iterdir():
        if p.suffix in (".hds", ".cbc", ".ucn", ".lst", ".csv", ".grb") or p.name == "mfsim.lst":
            p.unlink()
    # placeholder data file so that model.load_inputs works for the truth run
    def write(rows):
        with open(INP / "benzene_monitoring.csv", "w") as f:
            f.write("date,well,benzene_ug_L\n")
            f.writelines(f"{d.isoformat()},{w},{v}\n" for d, w, v in rows)
    write([(d, w, "1") for d in ROUNDS for w in WELLS])
    import model as M
    s = M.forward([TRUE["kd"], TRUE["half_life"]], tag="truth")
    rng = np.random.default_rng(SEED_NOISE)
    rows = []
    for d in ROUNDS:
        t = (d - T0).days
        block = []
        for w in WELLS:
            c = float(np.interp(t, s["time"], s[w])) * 10 ** rng.normal(0, SD_LOG10)
            block.append((d, w, f"<{DL:g}" if c < DL else (f"{c:.0f}" if c >= 100 else f"{c:.1f}")))
        rows += block
        if d == DUPLICATED_ROUND:
            rows += block                              # the planted repeated round
    write(rows)
    print("K geo-mean", np.exp(np.log(k_field()).mean()))
    for w in WELLS:
        print(w, [round(float(np.interp((d - T0).days, s["time"], s[w])), 1) for d in ROUNDS])
    print("rows", len(rows), "non-detects", sum(1 for r in rows if r[2].startswith("<")))


if __name__ == "__main__":
    main()
