"""HCA05: build the delivered steady-state Kessel plain model (inputs/HCA05/model/), the precipitation and pumping
records and the observed monthly heads (hidden true transient model + noise).   python make_inputs.py

Planted data problem: the pumping record is labelled m3/d but holds L/s (the request states the metered yearly
totals, which only the L/s reading reproduces)."""
from __future__ import annotations

import calendar
import shutil
import sys
from pathlib import Path

import flopy
import numpy as np
from scipy.ndimage import gaussian_filter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calib_util import MF6, run_mf6  # noqa: E402

INP = HERE.parents[1] / "inputs" / "HCA05"
NROW, NCOL, DX = 24, 32, 250.0
TOP, BOT = 70.0, 10.0
RECH_AVG_MM_YR = 150.0
WELLS = {"W1": ((0, 9, 19), 12.0), "W2": ((0, 12, 22), 16.0), "W3": ((0, 15, 18), 10.0)}   # cell, average L/s
OBS = {"OW-1": (7, 13), "OW-2": (12, 19), "OW-3": (17, 24), "OW-4": (11, 27)}                # 0-based row, col
TRUE = {"sy": 0.12, "f": 0.21}       # hidden
SEED_K, SEED_P, SEED_Q, SEED_NOISE = 5501, 5502, 5503, 5504
SD = 0.03
LPS = 86.4
YEARS = (2019, 2020, 2021)


def k_field():
    rng = np.random.default_rng(SEED_K)
    w = gaussian_filter(rng.normal(size=(NROW + 20, NCOL + 20)), sigma=3.0)[10:-10, 10:-10]
    w = (w - w.mean()) / w.std()
    return np.round(14.0 * np.exp(0.5 * w), 2)


def months():
    return [(y, m) for y in YEARS for m in range(1, 13)]


def precipitation():
    rng = np.random.default_rng(SEED_P)
    yfac = {2019: 1.0, 2020: 1.2, 2021: 0.8}
    out = []
    for y, m in months():
        p = 62.0 * (1 + 0.55 * np.cos(2 * np.pi * (m - 1) / 12)) * yfac[y] * rng.uniform(0.65, 1.35)
        out.append(round(float(p), 1))
    return out


def pumping():
    rng = np.random.default_rng(SEED_Q)
    out = []
    for y, m in months():
        seas = 1 + 0.75 * np.sin(2 * np.pi * (m - 4) / 12)           # summer peak
        grow = {2019: 0.95, 2020: 1.08, 2021: 1.15}[y]
        out.append([round(float(q * seas * grow * rng.uniform(0.92, 1.08)), 1) for _, q in WELLS.values()])
    return out


def build_steady(ws):
    sim = flopy.mf6.MFSimulation(sim_name="kessel", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-8, inner_dvclose=1e-9,
                         rcloserecord=[1e-7, "STRICT"], inner_maximum=300, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="kp", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW, ncol=NCOL, delr=DX, delc=DX, top=TOP, botm=BOT,
                            length_units="METERS")
    flopy.mf6.ModflowGwfic(gwf, strt=60.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k_field())
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RECH_AVG_MM_YR / 1000.0 / 365.25)
    # river along the western edge (column 1), stage falling from north to south
    riv = [((0, i, 0), round(52.0 - 2.0 * i / (NROW - 1), 3), 400.0, round(49.0 - 2.0 * i / (NROW - 1), 3))
           for i in range(NROW)]
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv, save_flows=True)
    wel = [(c, -q * LPS, n) for n, (c, q) in WELLS.items()]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, boundnames=True, save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="kp.hds", budget_filerecord="kp.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim


def main():
    INP.mkdir(parents=True, exist_ok=True)
    mdir = INP / "model"
    if mdir.exists():
        shutil.rmtree(mdir)
    sim = build_steady(mdir)
    sim.write_simulation(silent=True)
    run_mf6(mdir)
    hs = flopy.utils.HeadFile(mdir / "kp.hds").get_data()[0]
    for p in mdir.iterdir():
        if p.suffix in (".hds", ".cbc", ".lst", ".grb") or p.name == "mfsim.lst":
            p.unlink()
    P, Q = precipitation(), pumping()
    with open(INP / "precipitation.csv", "w") as f:
        f.write("month,precip_mm\n")
        f.writelines(f"{y}-{m:02d},{p:.1f}\n" for (y, m), p in zip(months(), P))
    with open(INP / "pumping.csv", "w") as f:               # planted problem: header says m3/d, values are L/s
        f.write("month,W1_m3_per_d,W2_m3_per_d,W3_m3_per_d\n")
        f.writelines(f"{y}-{m:02d},{q[0]:.1f},{q[1]:.1f},{q[2]:.1f}\n" for (y, m), q in zip(months(), Q))
    tot = {y: sum(sum(q) * LPS * calendar.monthrange(yy, m)[1] for (yy, m), q in zip(months(), Q) if yy == y)
           for y in YEARS}
    # truth run with the reference model code (import here: model.py reads the files just written)
    import model as M

    def write_heads(rows):
        with open(INP / "heads_2019_2021.csv", "w") as f:
            f.write("date," + ",".join(f"{n}_head_m" for n in OBS) + "\n")
            for (y, m), vals in zip(months(), rows):
                f.write(f"{y}-{m:02d}-{calendar.monthrange(y, m)[1]:02d}," + ",".join(f"{v:.2f}" for v in vals) + "\n")

    write_heads([[0.0] * 4] * 36)                    # placeholder so that model.load_inputs works for the truth run
    s = M.forward([TRUE["sy"], TRUE["f"]], tag="truth")
    rng = np.random.default_rng(SEED_NOISE)
    write_heads([[s[n][i] + rng.normal(0, SD) for n in OBS] for i in range(36)])
    print("steady heads min/max", hs.min(), hs.max(), "at obs", {n: round(float(hs[c]), 2) for n, c in OBS.items()})
    print("yearly pumping totals m3 (true, L/s reading):", {y: round(t) for y, t in tot.items()})
    print("yearly precipitation mm:", {y: round(sum(p for (yy, m), p in zip(months(), P) if yy == y), 1) for y in YEARS})
    for n in OBS:
        print(n, "range", round(float(s[n].min()), 2), round(float(s[n].max()), 2), "start", round(float(s[n + "_ss"]), 2))


if __name__ == "__main__":
    main()
