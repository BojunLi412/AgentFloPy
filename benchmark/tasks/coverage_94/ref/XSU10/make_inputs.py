"""XSU10 inputs: the Linton Brook summer flow model (complete MF6 flow simulation as text files, metres and days)
and the table of thermal inputs. Writes inputs/XSU10/. Fixed seed.

The delivered model has flow only: one layer of valley alluvium, the brook as SFR reaches with two tile-drain
outfalls (RUNOFF), UZF cells on the valley floor with rain and summer irrigation, a mover (MVR) that sends the
irrigation water the soil cannot take (rejected infiltration) to the brook, and hillslope inflow as GHB.
The solver has to add the heat-transport model (GWE with SFE, UZE, MVE).
"""
from __future__ import annotations

import shutil
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
OUT = Path(__file__).resolve().parents[2] / "inputs" / "XSU10"
NROW, NCOL, D = 15, 40, 50.0
STREAM_ROW = 7                       # 0-based: row 8
THICK = 15.0
INFLOW = 120.0 * 86.4                # 120 L/s at the head of the brook
OUTFALLS = {11: 6.0 * 86.4, 25: 4.0 * 86.4}      # reach (0-based) -> tile-drain discharge m3/d (6 and 4 L/s)
RAIN, IRRIGATION, VKS = 0.001, 0.007, 0.004      # m/d
FIELD_ROWS = [2, 3, 4, 5, 9, 10, 11, 12]         # 0-based rows 3-6 and 10-13
FIELD_COLS = (7, 30)                              # 0-based half-open: columns 8-30
RHK = 0.4


def fields():
    x = (np.arange(NCOL) + 0.5) * D
    top = 40.0 - 0.002 * x[None, :] + 0.006 * np.abs(np.arange(NROW) - STREAM_ROW)[:, None] * D
    top = np.round(top, 3)
    rng = np.random.default_rng(101010)
    from scipy.ndimage import gaussian_filter
    tex = gaussian_filter(rng.normal(size=(NROW, NCOL)), 2.0); tex /= tex.std()
    k = np.round(18.0 * np.exp(0.3 * tex), 2)
    return top, k


def make_sim(ws):
    top, k = fields()
    sim = flopy.mf6.MFSimulation(sim_name="linton", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=2, perioddata=[(1.0, 1, 1.0), (90.0, 18, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-5, inner_dvclose=1e-6, rcloserecord=[1e-3, "STRICT"],
                         outer_maximum=300, inner_maximum=300, linear_acceleration="BICGSTAB", filename="linton.ims")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="linton", save_flows=True, newtonoptions="NEWTON UNDER_RELAXATION")
    flopy.mf6.ModflowGwfdis(gwf, length_units="METERS", nlay=1, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=top, botm=top - THICK)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=k, save_specific_discharge=True)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1.0e-5, sy=0.20, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfic(gwf, strt=top - 4.5)
    ghb = [((0, i, j), float(top[i, j]) - 5.0, 40.0) for i in (0, NROW - 1) for j in range(NCOL)]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, pname="HILLSLOPE", filename="linton.ghb")
    pk, conn = [], []
    for j in range(NCOL):
        pk.append((j, (0, STREAM_ROW, j), D, 4.0, 0.002, float(top[STREAM_ROW, j]) - 4.0, 0.5, RHK, 0.035,
                   (1 if j in (0, NCOL - 1) else 2), 1.0, 0))
        c = [j]
        if j > 0:
            c.append(j - 1)
        if j < NCOL - 1:
            c.append(-(j + 1))
        conn.append(c)
    sp = [(0, "INFLOW", INFLOW)] + [(r, "RUNOFF", q) for r, q in OUTFALLS.items()]
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=NCOL, packagedata=pk, connectiondata=conn, time_conversion=86400.0, length_conversion=1.0,
                            mover=True, perioddata={0: sp}, pname="BROOK", filename="linton.sfr", save_flows=True)
    uz, per0, per1, mv = [], [], [], []
    n = 0
    for i in range(NROW):
        for j in range(NCOL):
            if i == STREAM_ROW:
                continue
            uz.append((n, (0, i, j), 1, -1, 0.5, VKS, 0.05, 0.35, 0.262, 4.0))
            irrigated = i in FIELD_ROWS and FIELD_COLS[0] <= j < FIELD_COLS[1]
            per0.append((n, RAIN, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
            per1.append((n, IRRIGATION if irrigated else RAIN, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
            mv.append(("SOIL", n, "BROOK", j, "FACTOR", 1.0))
            n += 1
    flopy.mf6.ModflowGwfuzf(gwf, nuzfcells=n, ntrailwaves=7, nwavesets=40, packagedata=uz, perioddata={0: per0, 1: per1},
                            mover=True, pname="SOIL", filename="linton.uzf", save_flows=True)
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=len(mv), maxpackages=2, packages=[("SOIL",), ("BROOK",)], perioddata={0: mv},
                            filename="linton.mvr")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="linton.hds", budget_filerecord="linton.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim


if __name__ == "__main__":
    md = OUT / "model"
    if md.exists():
        shutil.rmtree(md)
    md.mkdir(parents=True)
    sim = make_sim(md)
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, "\n".join(buf[-25:])
    top, k = fields()
    h = flopy.utils.HeadFile(md / "linton.hds")
    h0, h1 = h.get_data(kstpkper=(0, 0))[0], h.get_data(kstpkper=(17, 1))[0]
    print("depth to water: steady min/max %.2f %.2f, end min/max %.2f %.2f" % ((top - h0).min(), (top - h0).max(), (top - h1).min(), (top - h1).max()))
    lst = flopy.utils.Mf6ListBudget(md / "linton.lst")
    inc = lst.get_incremental()
    for row in (inc[0], inc[-1]):
        print({nme: round(float(row[nme]), 0) for nme in inc.dtype.names[3:] if abs(row[nme]) > 0})
    for p in list(md.iterdir()):
        if p.suffix in (".hds", ".cbc", ".bud", ".lst", ".grb") or p.name.startswith("."):
            p.unlink()
    (OUT / "thermal_inputs.csv").write_text(
        "quantity,value,unit\n"
        "initial temperature of aquifer and soil,10.5,C\n"
        "initial temperature of the brook,15.0,C\n"
        "temperature of the hillslope groundwater (general-head inflow),10.5,C\n"
        "temperature of the brook inflow at reach 1,19.0,C\n"
        "temperature of the tile-drain outfalls,12.0,C\n"
        "temperature of rain,14.0,C\n"
        "temperature of irrigation water,22.0,C\n"
        "porosity,0.30,-\n"
        "density of solids,2650,kg/m3\n"
        "specific heat of solids,800,J/kg/K\n"
        "density of water,1000,kg/m3\n"
        "specific heat of water,4180,J/kg/K\n"
        "thermal conductivity of water,0.58,W/m/K\n"
        "thermal conductivity of solids,2.5,W/m/K\n"
        "longitudinal thermal dispersivity,5.0,m\n"
        "transverse thermal dispersivity,0.5,m\n"
        "thermal conductivity of the streambed,1.8,W/m/K\n"
        "thickness of the streambed for conduction,0.5,m\n")
    print(sorted(p.name for p in md.iterdir()))
