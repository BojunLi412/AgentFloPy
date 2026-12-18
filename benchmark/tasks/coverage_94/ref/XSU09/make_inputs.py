"""XSU09 inputs: the Sutter Flats flow model (complete MF6 simulation as text files, feet and days), the release
points on the old landfill and the parameter ranges. Writes inputs/XSU09/. Fixed seed.

Features of the delivered model that matter for the task:
  - recharge is a plain RCHA package (no IFLOWFACE): for PRT it is a source distributed over the cell;
  - the wellfield wells sit in 400 ft cells of a transmissive aquifer and are weak sinks in most parameter combinations;
  - there are two RIV packages (RIVER for the Sutter River, CREEK for Mill Creek): both appear as "RIV" in the budget file.
The hidden data problem is in parameter_ranges.csv: the porosity range is 22 to 30 with the unit "fraction" (it is %).
"""
from __future__ import annotations

import shutil
from pathlib import Path

import flopy
import numpy as np
from matplotlib.path import Path as MplPath

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
OUT = Path(__file__).resolve().parents[2] / "inputs" / "XSU09"
NLAY, NROW, NCOL, D = 2, 36, 48, 400.0
OUTLINE = [(0, 1500), (2600, 300), (7800, 0), (13500, 500), (18300, 1900), (19200, 6500), (18500, 11800), (15500, 14100),
           (9500, 14400), (4200, 13700), (700, 12300), (0, 7000)]
IN_PER_YR = 1.0 / 12.0 / 365.25               # ft/d per inch/yr
RCH_ALLUVIUM_IN, RCH_TILL_IN = 12.0, 12.0
K1, K2 = 25.0, 220.0
WELLS = [("WF-1", 2, 13, 21, 110.0), ("WF-2", 2, 18, 20, 110.0), ("WF-3", 2, 23, 21, 110.0)]   # name, lay, row, col (1-based), gpm
OTHER_WELLS = [("IRR-A", 2, 8, 12, 60.0), ("IRR-B", 2, 28, 10, 45.0)]
GPM = 192.5                                   # ft3/d per gpm
CREEK_CELLS = [(27, 3 + k) for k in range(0, 12)] + [(26, 15), (25, 16), (24, 17)]      # 0-based row, col
LANDFILL = (10400.0, 12800.0, 6400.0, 8800.0)  # xmin, xmax, ymin, ymax (columns 27-32, rows 15-20)


def geometry():
    xc = (np.arange(NCOL) + 0.5) * D
    yc = NROW * D - (np.arange(NROW) + 0.5) * D
    X, Y = np.meshgrid(xc, yc)
    act = MplPath(OUTLINE).contains_points(np.column_stack([X.ravel(), Y.ravel()])).reshape(NROW, NCOL)
    till = np.zeros_like(act)                                 # (no till plain in the final design)
    top = np.round(256.0 + 0.0030 * X, 1)
    botm1 = np.round(214.0 + 0.0004 * X, 1)
    botm2 = botm1 - 100.0
    return dict(xc=xc, yc=yc, X=X, Y=Y, act=act, till=till, top=top, botm=np.stack([botm1, botm2]))


def make_sim(ws, g, creek_stage=None):
    act, till = g["act"], g["till"]
    sim = flopy.mf6.MFSimulation(sim_name="sutter", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-3, "STRICT"],
                         outer_maximum=300, inner_maximum=300, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="sutter", save_flows=True, newtonoptions="NEWTON UNDER_RELAXATION")
    idom = np.stack([(act & ~till).astype(int), act.astype(int)])
    flopy.mf6.ModflowGwfdis(gwf, length_units="FEET", nlay=NLAY, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=g["top"],
                            botm=g["botm"], idomain=idom)
    rng = np.random.default_rng(90909)
    from scipy.ndimage import gaussian_filter
    tex = gaussian_filter(rng.normal(size=(NROW, NCOL)), 3.0); tex /= tex.std()
    k2 = np.round(K2 * np.exp(0.30 * tex), 1)
    k = np.stack([np.full((NROW, NCOL), K1), k2])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=k, k33=k / 10.0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=np.stack([g["top"] - 5.0, g["top"] - 5.0]))
    rch = np.where(till, RCH_TILL_IN, RCH_ALLUVIUM_IN) * IN_PER_YR
    flopy.mf6.ModflowGwfrcha(gwf, recharge=np.where(act, rch, 0.0), pname="RCH")
    riv = []
    rows = [i for i in range(NROW) if (act[i] & ~till[i]).any()]
    for n, i in enumerate(rows):
        j = int(np.where(act[i] & ~till[i])[0].min())
        stage = 251.0 - 4.0 * n / (len(rows) - 1)
        riv.append(((0, i, j), round(stage, 2), 30000.0, round(stage - 8.0, 2)))
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv, pname="RIVER", filename="sutter.riv")
    # Mill Creek: a small gaining creek in the south-west, also a RIV package
    creek = []
    for n, (i, j) in enumerate(CREEK_CELLS):
        assert act[i, j]
        if creek_stage is not None:
            creek.append(((0, i, j), creek_stage[n], 4000.0, round(creek_stage[n] - 3.0, 2)))
    if creek:
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data=creek, pname="CREEK", filename="sutter.creek")
    ghb = []
    for i in range(NROW):
        if act[i].any():
            j = int(np.where(act[i])[0].max())
            ghb.append(((1, i, j), 296.0, 3000.0))
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, pname="GHB")
    wel = [((l - 1, r - 1, c - 1), -q * GPM, nm) for nm, l, r, c, q in WELLS + OTHER_WELLS]
    for cid, q, nm in wel:
        assert idom[cid] == 1, nm
    flopy.mf6.ModflowGwfwel(gwf, boundnames=True, stress_period_data=wel, pname="WEL")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="sutter.hds", budget_filerecord="sutter.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim, idom


if __name__ == "__main__":
    g = geometry()
    md = OUT / "model"
    if md.exists():
        shutil.rmtree(md)
    md.mkdir(parents=True)
    # first without the creek, to set the creek stage 2 ft below the natural water table (a gaining creek)
    import tempfile
    tmp = Path(tempfile.mkdtemp(prefix="xsu09gen_"))
    sim0, _ = make_sim(tmp, g)
    sim0.write_simulation(silent=True)
    assert sim0.run_simulation(silent=True)[0]
    h0 = flopy.utils.HeadFile(tmp / "sutter.hds").get_data()
    stage = [round(float(h0[0, i, j]) - 2.0, 2) for i, j in CREEK_CELLS]
    shutil.rmtree(tmp, ignore_errors=True)
    sim, idom = make_sim(md, g, creek_stage=stage)
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, "\n".join(buf[-25:])
    h = flopy.utils.HeadFile(md / "sutter.hds").get_data()
    a1, a2 = idom[0] == 1, idom[1] == 1
    print("active", a1.sum(), a2.sum(), "head L1 range", h[0][a1].min(), h[0][a1].max(), "depth to water L1 min", (g["top"] - h[0])[a1].min(),
          "sat thick L1 min", (h[0] - g["botm"][0])[a1].min(), "head L2", h[1][a2].min(), h[1][a2].max(),
          "L2 head above its top (min)", (h[1] - g["botm"][0])[a2].min())
    cb = flopy.utils.CellBudgetFile(md / "sutter.cbc")
    for nm in ("RIV", "GHB", "WEL", "RCHA"):
        for q in cb.get_data(text=nm):
            q = q["q"]
            print(nm, round(q.sum(), 0), "in", round(q[q > 0].sum(), 0), "out", round(q[q < 0].sum(), 0))
    print("head along row 18 L2", np.round(h[1, 17, ::4], 1))
    s = [["." if a2[i, j] else " " for j in range(NCOL)] for i in range(NROW)]
    for i in range(NROW):
        for j in range(NCOL):
            if a2[i, j] and not a1[i, j]:
                s[i][j] = "t"
    for nm, l, r, c, q in WELLS + OTHER_WELLS:
        s[r - 1][c - 1] = "W" if nm.startswith("WF") else "i"
    x0, x1, y0, y1 = LANDFILL
    for i in range(NROW):
        for j in range(NCOL):
            if x0 < g["xc"][j] < x1 and y0 < g["yc"][i] < y1:
                s[i][j] = "L" if a1[i, j] else "l"
    print("\n".join("".join(r) for r in s))
    for p in list(md.iterdir()):
        if p.suffix in (".hds", ".cbc", ".bud", ".lst", ".grb") or p.name.startswith("."):
            p.unlink()
    # release points: 200 ft lattice over the landfill (12 x 12 points)
    with open(OUT / "release_points.csv", "w") as f:
        f.write("id,x_ft,y_ft\n")
        n = 0
        for y in np.arange(y1 - 100.0, y0, -200.0):
            for x in np.arange(x0 + 100.0, x1, 200.0):
                n += 1
                f.write(f"{n},{x:.0f},{y:.0f}\n")
    assert n == 144
    (OUT / "parameter_ranges.csv").write_text(
        "parameter,meaning,low,high,unit\n"
        "k_mult,multiplier for the hydraulic conductivity of both layers (horizontal and vertical),0.6,1.6,-\n"
        "recharge,recharge on the whole model area,9,15,in/yr\n"
        "porosity,effective porosity of both layers,22,30,fraction\n"
        "ghb_head,head of the eastern general-head boundary,292,300,ft\n")
    print(open(OUT / "parameter_ranges.csv").read())
