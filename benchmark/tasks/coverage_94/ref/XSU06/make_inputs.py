"""XSU06 inputs: the Alder Creek basin model (complete MF6 simulation as text files) and the 30 parameter sets.
Writes inputs/XSU06/model/ and inputs/XSU06/parameter_sets.csv. Fixed seeds.

The model is the "calibrated average-conditions model" of the story: steady state, three layers, irregular basin
outline, SFR creek with a tributary, lake GHB, existing wells. Settings that matter for the task:
  - NPF uses K33OVERK (k33 holds Kv/Kh ratios);
  - STO is present (left from an earlier pumping-test simulation) with ICONVERT 0 in every layer;
  - WEL holds the 7 existing wells in PERIOD 1.
"""
from __future__ import annotations

import shutil
from pathlib import Path

import flopy
import numpy as np
from matplotlib.path import Path as MplPath

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
OUT = Path(__file__).resolve().parents[2] / "inputs" / "XSU06"
NLAY, NROW, NCOL, D = 3, 40, 56, 250.0
OUTLINE = [(900, 600), (3300, 250), (6400, 450), (9800, 300), (12900, 900), (13700, 3600), (13200, 6700), (11500, 9300),
           (8600, 9750), (5200, 9500), (2300, 9100), (500, 6800), (300, 3400)]
LAKE_STAGE = 251.0
N_SETS = 30


def lhs(rng, n):
    return (rng.permutation(n) + rng.random(n)) / n


def stream_paths():
    """Main stem from the north to the lake at the south edge; East Fork joins it. Lists of (row, col), 0-based."""
    main = []
    col = 30
    for row in range(2, 38):
        if row in (6, 7, 8):
            col -= 1
        elif row in (13, 14):
            col += 1
        elif row in (20, 21, 22, 23):
            col -= 1
        elif row in (29, 30):
            col += 1
        elif row in (34,):
            col -= 1
        main.append((row, col))
    fork = []
    row, col = 9, 47
    while True:
        fork.append((row, col))
        if (row + 1, col - 1) == (19, 29 + 0) or len(fork) > 40:
            break
        # head south-west until it reaches the main stem at row 19
        if col > main[19 - 2][1] + 1 and len(fork) % 2 == 1:
            col -= 1
        elif row < 19:
            row += 1
        else:
            col -= 1
        if (row, col) == main[19 - 2]:
            break
    return main, fork


def build():
    xc = (np.arange(NCOL) + 0.5) * D
    yc = NROW * D - (np.arange(NROW) + 0.5) * D
    X, Y = np.meshgrid(xc, yc)
    act = MplPath(OUTLINE).contains_points(np.column_stack([X.ravel(), Y.ravel()])).reshape(NROW, NCOL)
    main, fork = stream_paths()
    return xc, yc, X, Y, act, main, fork



EXIST_WELLS = [  # name, layer, row, col (1-based), rate m3/d
    ("MUN-1", 3, 12, 22, -1800.0), ("MUN-2", 3, 16, 36, -1500.0), ("MUN-3", 3, 27, 31, -2000.0),
    ("IRR-1", 1, 8, 28, -350.0), ("IRR-2", 1, 18, 24, -400.0), ("IRR-3", 1, 24, 30, -450.0), ("IRR-4", 1, 31, 20, -300.0)]
INFLOW_MAIN, INFLOW_FORK = 9000.0, 3500.0       # m3/d at the two headwater reaches
RECH_UP, RECH_VALLEY = 5.0e-4, 4.0e-4            # m/d
K_OUTWASH, K_TILLPLAIN, K_TILL, K_SST, K_SST_FRACT = 28.0, 6.0, 0.05, 5.0, 15.0
RHK, MANNING = 0.25, 0.035


def fields():
    xc, yc, X, Y, act, main, fork = build()
    sx = np.array([xc[c] for r, c in main + fork]); sy = np.array([yc[r] for r, c in main + fork])
    dist = np.sqrt((X[..., None] - sx) ** 2 + (Y[..., None] - sy) ** 2).min(axis=2)
    top = 252.0 + 0.0035 * Y + 0.006 * dist
    top = np.round(top, 2)
    b1 = np.round(252.0 + 0.0035 * Y + 0.002 * dist - 25.0, 2)     # alluvium / drift thickens under the uplands
    botm = np.stack([b1, b1 - 8.0, b1 - 68.0])
    rng = np.random.default_rng(60606)
    # layer 1: outwash within 800 m of a stream, till plain elsewhere, with a smooth lognormal texture
    noise = rng.normal(size=(NROW, NCOL))
    from scipy.ndimage import gaussian_filter
    tex = gaussian_filter(noise, 2.5); tex = tex / tex.std()
    k1 = np.where(dist < 800.0, K_OUTWASH, K_TILLPLAIN) * np.exp(0.35 * tex)
    tex3 = gaussian_filter(rng.normal(size=(NROW, NCOL)), 4.0); tex3 = tex3 / tex3.std()
    band = np.abs((X - 2500.0) * 0.6 - (Y - 1000.0) * 0.8 + 2600.0) < 600.0      # fractured band striking NE
    k3 = np.where(band, K_SST_FRACT, K_SST) * np.exp(0.25 * tex3)
    k = np.stack([np.round(k1, 3), np.full((NROW, NCOL), K_TILL), np.round(k3, 3)])
    rech = np.where(dist < 800.0, RECH_VALLEY, RECH_UP)
    return dict(xc=xc, yc=yc, X=X, Y=Y, act=act, main=main, fork=fork, dist=dist, top=top, botm=botm, k=k, rech=rech)


def sfr_data(f):
    """Reach list: main stem reaches 1-36 (north to south), East Fork reaches 37-64 (joins main reach 18)."""
    main, fork, top = f["main"], f["fork"], f["top"]
    reaches = main + fork
    n = len(reaches)
    pk, conn = [], []
    def rlen(a, b):
        return D * float(np.hypot(a[0] - b[0], a[1] - b[1]))
    for i, (r, c) in enumerate(reaches):
        is_main = i < len(main)
        seq = main if is_main else fork
        j = i if is_main else i - len(main)
        nxt = seq[j + 1] if j + 1 < len(seq) else (main[18 - 1] if not is_main else None)
        prv = seq[j - 1] if j > 0 else None
        half = 0.5 * (rlen((r, c), nxt) if nxt else D) + 0.5 * (rlen((r, c), prv) if prv else D)
        rtp = float(top[r, c] - 2.0)
        if nxt is not None:
            slope = max((top[r, c] - top[nxt]) / rlen((r, c), nxt), 5e-4)
        else:
            slope = 3.5e-3
        width = 7.0 if is_main else 3.5
        ncon = (1 if prv else 0) + (1 if nxt else 0)
        if is_main and j == 17:
            ncon += 1                       # the fork joins here
        pk.append((i, (0, r, c), round(half, 1), width, round(float(slope), 5), round(rtp, 2), 0.5, RHK, MANNING, ncon, 1.0, 0))
        cn = [i]
        if prv:
            cn.append(i - 1)
        if is_main and j == 17:
            cn.append(n - 1)                # last fork reach flows in
        if nxt:
            cn.append(-(i + 1) if (is_main or j + 1 < len(seq)) else -(18 - 1))
        conn.append(cn)
    return pk, conn


def make_sim(ws, f, strt=None):
    act = f["act"]
    sim = flopy.mf6.MFSimulation(sim_name="alder", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-5, outer_maximum=200, inner_maximum=200,
                         inner_dvclose=1e-6, rcloserecord=[1e-3, "STRICT"], linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="alder", save_flows=True, newtonoptions="NEWTON UNDER_RELAXATION")
    idom = np.repeat(act[None].astype(int), NLAY, axis=0)
    flopy.mf6.ModflowGwfdis(gwf, length_units="METERS", nlay=NLAY, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=f["top"],
                            botm=f["botm"], idomain=idom)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=f["k"], k33=[0.1, 0.1, 0.1], k33overk=True, save_specific_discharge=True)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=[1.0e-5, 1.0e-5, 4.0e-6], sy=[0.15, 0.05, 0.05], steady_state={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=np.repeat((f["top"] - 4.0)[None], NLAY, axis=0) if strt is None else strt)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=np.where(act, f["rech"], 0.0))
    pk, conn = sfr_data(f)
    nmain = len(f["main"])
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=len(pk), packagedata=pk, connectiondata=conn, time_conversion=86400.0,
                            length_conversion=1.0, save_flows=True, budget_filerecord="alder.sfr.bud",
                            perioddata={0: [(0, "INFLOW", INFLOW_MAIN), (nmain, "INFLOW", INFLOW_FORK)]}, pname="SFR")
    ghb = []
    for j in range(NCOL):
        rows = np.where(act[:, j])[0]
        if len(rows) and rows.max() >= 36 and f["botm"][0, rows.max(), j] < LAKE_STAGE - 3.0:
            ghb.append(((0, int(rows.max()), j), LAKE_STAGE, 100.0))
            ghb.append(((2, int(rows.max()), j), LAKE_STAGE, 40.0))
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, pname="LAKE")
    wel = [((l - 1, r - 1, c - 1), q, nm) for nm, l, r, c, q in EXIST_WELLS]
    for (cid, q, nm) in wel:
        assert act[cid[1], cid[2]]
    flopy.mf6.ModflowGwfwel(gwf, boundnames=True, stress_period_data={0: wel}, pname="WEL")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="alder.hds", budget_filerecord="alder.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim, gwf


if __name__ == "__main__":
    import tempfile
    f = fields()
    print("active", f["act"].sum(), "reaches", len(f["main"]), len(f["fork"]))
    # 1) run once to get the calibrated heads, 2) write the delivered model with those heads as starting heads
    tmp = Path(tempfile.mkdtemp(prefix="xsu06gen_"))
    sim, gwf = make_sim(tmp, f)
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, "\n".join(buf[-25:])
    h = flopy.utils.HeadFile(tmp / "alder.hds").get_data()
    h = np.where(np.abs(h) > 1e20, f["top"][None] - 4.0, h)
    md = OUT / "model"
    if md.exists():
        shutil.rmtree(md)
    md.mkdir(parents=True)
    sim2, gwf2 = make_sim(md, f, strt=np.round(h, 3))
    sim2.write_simulation(silent=True)
    ok, _ = sim2.run_simulation(silent=True)
    assert ok
    h2 = flopy.utils.HeadFile(md / "alder.hds").get_data()
    act = f["act"]
    print("water table depth below land surface: min %.2f max %.2f" % ((f["top"] - h2[0])[act].min(), (f["top"] - h2[0])[act].max()))
    print("saturated thickness layer 1: min %.2f" % (h2[0] - f["botm"][0])[act].min())
    b = flopy.utils.CellBudgetFile(md / "alder.sfr.bud")
    print([n.decode().strip() for n in b.get_unique_record_names()])
    ext = b.get_data(text="EXT-OUTFLOW")[0]["q"]
    gw = b.get_data(text="GWF")[0]["q"]
    print("outflow at last main reach m3/d", ext[len(f["main"]) - 1], "L/s", ext[len(f["main"]) - 1] / 86.4, "net stream gain", -gw.sum())
    lst = flopy.utils.Mf6ListBudget(md / "alder.lst")
    inc = lst.get_incremental()[-1]
    print({n: round(float(inc[n]), 1) for n in inc.dtype.names[3:]})
    for p in list(md.iterdir()):          # no binary or listing output in the delivered folder
        if p.suffix in (".hds", ".cbc", ".bud", ".lst", ".grb") or p.name.startswith("."):
            p.unlink()
    print(sorted(p.name for p in md.iterdir()), sum(p.stat().st_size for p in md.iterdir()) / 1e6, "MB")
    shutil.rmtree(tmp, ignore_errors=True)
    # parameter sets
    rng = np.random.default_rng(60607)
    u = np.column_stack([lhs(rng, N_SETS) for _ in range(6)])
    km1 = 10 ** (-0.25 + 0.5 * u[:, 0])            # multiplier of layer-1 K, 0.56-1.78
    km3 = 10 ** (-0.30 + 0.6 * u[:, 1])            # multiplier of layer-3 K, 0.5-2
    kvt = 10 ** (np.log10(0.002) + u[:, 2] * np.log10(0.02 / 0.002))   # Kv of the till, m/d
    rm = 0.8 + 0.4 * u[:, 3]                       # recharge multiplier
    sbk = 10 ** (np.log10(1.0e-6) + u[:, 4] * np.log10(8.0e-6 / 1.0e-6))  # streambed K, m/s
    sy = 0.10 + 0.14 * u[:, 5]
    with open(OUT / "parameter_sets.csv", "w") as fcsv:
        fcsv.write("set,k_mult_layer1,k_mult_layer3,kv_till_m_per_d,recharge_mult,streambed_k_m_per_s,sy_layer1\n")
        for i in range(N_SETS):
            fcsv.write(f"{i + 1},{km1[i]:.3f},{km3[i]:.3f},{kvt[i]:.4f},{rm[i]:.3f},{sbk[i]:.2e},{sy[i]:.3f}\n")
    print(open(OUT / "parameter_sets.csv").read()[:300])
