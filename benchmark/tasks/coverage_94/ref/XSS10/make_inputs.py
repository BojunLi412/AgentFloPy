"""XSS10: writes what the dam owner hands over (tasks/coverage_94/inputs/XSS10/).

    model/                    the valley model: a complete, runnable MF6 simulation (text files only), steady state,
                              reservoir at 300.0 m, no grout curtain, no drains, one coarse grid (12 m cells)
    grouting_schedule.csv     panel, east_from_m, east_to_m, top_elev_m, bottom_elev_m, completion_day, residual_lugeon
    reservoir_levels.csv      day, level_m   (reservoir level; the flood of days 52-56)

The valley model holds what the request does not repeat: the outline of the active rock mass, the conductivity
field (four units, a fault zone, a smooth variation), the anisotropy ratios (K22OVERK, K33OVERK), the specific
storage, the reservoir and tailwater cells and the abutment boundary.
Nothing in the files is wrong (the task has no hidden data problem)."""
import shutil, sys
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import INPUTS, MF6, run_mf6, clean_binaries

OUT = INPUTS / "XSS10"
NLAY, NROW, NCOL, DX = 4, 36, 40, 12.0
XO, YO = 2000.0, 5000.0                      # site coordinates of the lower-left corner (E, N)
TOP, BOTM = 270.0, [258.0, 240.0, 216.0, 180.0]
KBASE = [6.0e-6, 2.5e-6, 1.0e-6, 3.0e-7]     # m/s, K in the x direction (along the strike of the foliation)
FAULT_MULT = [8.0, 8.0, 8.0, 3.0]
R22, R33 = 0.3, 0.5                          # K22/K, K33/K of the untreated rock
SS = [4.0e-5, 2.0e-5, 1.0e-5, 5.0e-6]        # 1/m
H_RES, H_TW = 300.0, 272.0
GHB_W, GHB_E, GHB_C = 290.0, 286.0, 2.0e-5   # abutment heads (m) and conductance per cell (m2/s)

# active outline: first and last active column (1-based) of every row (1-based)
OUTLINE = {**{r: (1, 40) for r in range(1, 10)}, **{r: (2, 39) for r in range(10, 13)},
           **{r: (3, 38) for r in range(13, 25)}, **{r: (5, 36) for r in range(25, 29)},
           **{r: (7, 34) for r in range(29, 33)}, **{r: (9, 32) for r in range(33, 37)}}
# reservoir bed (upstream of the clay blanket that covers rows 14-16), tailwater pool (downstream of the stilling basin)
RES = {**{r: (4, 37) for r in range(1, 7)}, **{r: (6, 35) for r in range(7, 11)}, **{r: (9, 32) for r in range(11, 14)}}
TW = {r: (15, 26) for r in range(23, 37)}

PANELS = [  # panel, east from, east to, top, bottom, completion day, residual Lugeon
    ("P1", 2096.0, 2132.0, 270.0, 240.0, 5, 3.0), ("P3", 2168.0, 2204.0, 270.0, 216.0, 10, 1.5),
    ("P5", 2240.0, 2276.0, 270.0, 216.0, 15, 1.5), ("P7", 2312.0, 2348.0, 270.0, 228.0, 20, 2.0),
    ("P2", 2132.0, 2168.0, 270.0, 228.0, 26, 2.0), ("P6", 2276.0, 2312.0, 270.0, 216.0, 31, 2.0),
    ("P8", 2348.0, 2384.0, 270.0, 240.0, 36, 3.0), ("P4", 2204.0, 2240.0, 270.0, 216.0, 43, 4.0)]
LEVELS = [(0.0, 300.0), (52.0, 300.0), (52.125, 300.6), (52.25, 301.9), (52.375, 303.6), (52.5, 305.0), (52.625, 306.0),
          (52.75, 306.4), (52.875, 306.1), (53.0, 305.4), (53.25, 303.9), (53.5, 302.7), (54.0, 301.3), (55.0, 300.3),
          (56.0, 300.0), (60.0, 300.0)]


def kfield():
    xc = XO + (np.arange(NCOL) + 0.5) * DX
    yc = YO + NROW * DX - (np.arange(NROW) + 0.5) * DX
    E, N = np.meshgrid(xc, yc)
    k = np.zeros((NLAY, NROW, NCOL))
    # fault zone: a 24 m wide band along the line from (E 2190, N 5432) to (E 2250, N 5000)
    ex, ny = 2250.0 - 2190.0, 5000.0 - 5432.0
    ln = np.hypot(ex, ny)
    dist = np.abs((E - 2190.0) * ny - (N - 5432.0) * ex) / ln
    fault = dist <= 12.0
    for l in range(NLAY):
        f = np.exp(0.35 * np.sin(2 * np.pi * (E - XO) / 310.0 + 0.7 + 0.9 * l) * np.cos(2 * np.pi * (N - YO) / 270.0 - 0.4)
                   + 0.20 * np.sin(2 * np.pi * (E + N) / 170.0 + 1.3 * l))
        k[l] = KBASE[l] * f * np.where(fault, FAULT_MULT[l], 1.0)
    # three significant digits, as a client's model file would have
    k = np.array([[float(f"{v:.3e}") for v in row] for row in k.reshape(-1, NCOL)]).reshape(k.shape)
    return k, fault


def build(ws):
    idomain = np.zeros((NLAY, NROW, NCOL), dtype=int)
    for r, (a, b) in OUTLINE.items():
        idomain[:, r - 1, a - 1:b] = 1
    k, fault = kfield()
    sim = flopy.mf6.MFSimulation(sim_name="valley", sim_ws=str(ws), exe_name=str(MF6), verbosity_level=0)
    flopy.mf6.ModflowTdis(sim, time_units="seconds", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-6, outer_maximum=200, inner_maximum=300,
                         inner_dvclose=1e-7, rcloserecord=[1e-8, "strict"], linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="valley", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, length_units="meters", nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DX, delc=DX, top=TOP,
                            botm=BOTM, idomain=idomain, xorigin=XO, yorigin=YO)
    flopy.mf6.ModflowGwfic(gwf, strt=285.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k22overk=True, k33overk=True, k22=R22, k33=R33)
    ss = np.zeros((NLAY, NROW, NCOL))
    for l in range(NLAY):
        ss[l] = SS[l]
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=ss, sy=0.0, steady_state={0: True})
    res = [((0, r - 1, c - 1), H_RES) for r, (a, b) in RES.items() for c in range(a, b + 1)]
    tw = [((0, r - 1, c - 1), H_TW) for r, (a, b) in TW.items() for c in range(a, b + 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: res}, pname="reservoir", filename="valley.reservoir.chd")
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: tw}, pname="tailwater", filename="valley.tailwater.chd")
    ghb = []
    for r in range(10, 31):
        a, b = OUTLINE[r]
        for l in (0, 1):
            ghb.append(((l, r - 1, a - 1), GHB_W, GHB_C))
            ghb.append(((l, r - 1, b - 1), GHB_E, GHB_C))
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: ghb}, pname="abutments", filename="valley.abutments.ghb")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="valley.hds", budget_filerecord="valley.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    return sim, dict(n_res=len(res), n_tw=len(tw), n_ghb=len(ghb), n_active=int(idomain[0].sum()), n_fault=int(fault.sum()))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ws = OUT / "model"
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir()
    sim, info = build(ws)
    run_mf6(ws)                      # prove that the delivered model runs
    h = flopy.utils.HeadFile(ws / "valley.hds").get_data()
    info["head_range_active"] = [float(h[h < 1e29].min()), float(h[h < 1e29].max())]
    clean_binaries(ws)               # the solver gets text files only
    for p in list(ws.iterdir()):
        if p.suffix in (".lst", ".csv") or p.name == "mfsim.lst":
            p.unlink()
    with open(OUT / "grouting_schedule.csv", "w") as f:
        f.write("panel,east_from_m,east_to_m,top_elev_m,bottom_elev_m,completion_day,residual_lugeon\n")
        for p in PANELS:
            f.write(f"{p[0]},{p[1]:.1f},{p[2]:.1f},{p[3]:.1f},{p[4]:.1f},{p[5]:d},{p[6]:.1f}\n")
    with open(OUT / "reservoir_levels.csv", "w") as f:
        f.write("day,level_m\n")
        for d, l in LEVELS:
            f.write(f"{d:.3f},{l:.1f}\n")
    size = sum(p.stat().st_size for p in OUT.rglob("*") if p.is_file())
    print(info, f"total size {size / 1e6:.2f} MB")
    print(sorted(str(p.relative_to(OUT)) for p in OUT.rglob("*") if p.is_file()))


if __name__ == "__main__":
    main()
