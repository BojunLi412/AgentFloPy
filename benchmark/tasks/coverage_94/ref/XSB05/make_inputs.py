"""XSB05: generates the handed-over basin model inputs/XSB05/model/ (MODFLOW 6, feet and days), inputs/XSB05/scenario_B.csv
and inputs/XSB05/replacement_wells.csv.  Everything is synthetic with a fixed seed.

The replacement-well file carries the planted data problem: easting and northing of R-2 are transposed.
Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python make_inputs.py
"""
import os, shutil
import numpy as np
import flopy
from scipy.ndimage import gaussian_filter

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, "..", "..", "inputs", "XSB05"))
NLAY, NROW, NCOL, DX = 3, 30, 36, 1320.0
X0, Y0 = 6250000.0, 2180000.0
DPY = 365.25
HIST_YEARS, FC_YEARS = 10, 20            # 2016-2025 history, 2026-2045 forecast (period 1 = steady state of 2015)
NSTP = 12
MUNI = {"M-1": (9, 13), "M-2": (14, 21), "M-3": (19, 15), "M-4": (22, 25)}   # row, col (0-based)
MUNI_Q2015 = {"M-1": -240000.0, "M-2": -290000.0, "M-3": -260000.0, "M-4": -220000.0}   # ft3/d
R_TRUE = {"R-1": (6265050.0, 2204290.0), "R-2": (6270200.0, 2209830.0)}                 # ft (model coordinate system)
R_RATE_AFY = 600.0


def muni_factor(year):
    """municipal pumping relative to 2015: +2 %/yr to 2025, +1.5 %/yr afterwards (as built into the handed-over model)"""
    return 1.02 ** (min(year, 2025) - 2015) * 1.015 ** max(year - 2025, 0)


def fields():
    rng = np.random.default_rng(505)
    def smooth(sig):
        f = gaussian_filter(rng.standard_normal((NROW, NCOL)), sig, mode="nearest")
        return (f - f.mean()) / f.std()
    yy, xx = np.mgrid[0:NROW, 0:NCOL]
    # irregular basin outline: an ellipse with a wavy edge, cut by a bedrock spur in the north-east
    ang = np.arctan2(yy - 14.5, xx - 17.5)
    rad = np.hypot((xx - 17.5) / 17.5, (yy - 14.5) / 14.5)
    idom = (rad < 0.97 + 0.06 * np.sin(3 * ang) + 0.04 * np.cos(5 * ang)).astype(int)
    idom[(yy < 9) & (xx > 26) & (yy + 0.6 * (35 - xx) < 9)] = 0
    top = 320.0 - 40.0 * xx / NCOL + 4.0 * smooth(5.0)
    bot1 = top - 200.0 + 8.0 * smooth(6.0)
    bot2 = bot1 - 250.0 + 10.0 * smooth(6.0)
    bot3 = bot2 - 350.0 + 12.0 * smooth(7.0)
    k1 = 10 ** (np.log10(40.0) + 0.20 * smooth(4.0))
    k2 = 10 ** (np.log10(8.0) + 0.25 * smooth(5.0))
    k3 = 10 ** (np.log10(5.0) + 0.25 * smooth(5.0))
    rch = 0.9e-3 * (1.0 + 0.35 * smooth(6.0)).clip(0.4, 1.8)
    ib1 = np.round(np.clip(18.0 + 5.0 * smooth(5.0), 8.0, 30.0), 1)      # shallow clay in layer 1, ft
    ib2 = np.round(np.clip(60.0 + 15.0 * smooth(5.0), 30.0, 95.0), 1)    # interbeds of layer 2, ft
    ib3 = np.round(np.clip(90.0 + 20.0 * smooth(5.0), 45.0, 140.0), 1)   # interbeds of layer 3, ft
    return dict(idom=idom, top=np.round(top, 1), bot1=np.round(bot1, 1), bot2=np.round(bot2, 1), bot3=np.round(bot3, 1),
                k1=np.round(k1, 2), k2=np.round(k2, 2), k3=np.round(k3, 2), rch=np.round(rch, 6), ib1=ib1, ib2=ib2, ib3=ib3)


def river(f):
    """river across the basin from north-west to the outlet in the east (layer 1)"""
    cells, r = [], 6.0
    for c in range(2, NCOL - 1):
        r += 0.42
        rr = int(round(r))
        if f["idom"][rr, c] == 1:
            stage = float(f["top"][rr, c]) - 18.0
            cells.append(((0, rr, c), round(stage, 2), 25000.0, round(stage - 8.0, 2)))
    return cells


IRR_WELLS = [(5, 10), (6, 18), (8, 24), (11, 7), (12, 28), (15, 11), (17, 30), (20, 8), (23, 13), (24, 20), (26, 16), (19, 23)]


def build(ws):
    f = fields()
    shutil.rmtree(ws, ignore_errors=True)
    nper = 1 + HIST_YEARS + FC_YEARS
    sim = flopy.mf6.MFSimulation(sim_name="basin", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, 1, 1.0)] + [(DPY, NSTP, 1.0)] * (HIST_YEARS + FC_YEARS), time_units="days",
                          start_date_time="2015-12-31")
    flopy.mf6.ModflowIms(sim, print_option="summary", outer_dvclose=1e-5, outer_maximum=200, inner_maximum=300, inner_dvclose=1e-6,
                         rcloserecord=0.1, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="basin", save_flows=True)
    idom = np.repeat(f["idom"][None], NLAY, axis=0)
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DX, delc=DX, top=f["top"], botm=[f["bot1"], f["bot2"], f["bot3"]],
                            idomain=idom, xorigin=X0, yorigin=Y0, length_units="feet")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=[f["k1"], f["k2"], f["k3"]], k33=[0.02, 0.02, 0.05])
    flopy.mf6.ModflowGwfic(gwf, strt=np.repeat((f["top"] - 20.0)[None], NLAY, axis=0))
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], ss=0.0, sy=0.15, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfrcha(gwf, recharge=f["rch"])
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data={0: river(f)})
    irr = [((0, r, c), -42000.0 - 3000.0 * (i % 4)) for i, (r, c) in enumerate(IRR_WELLS)]
    assert all(f["idom"][r, c] == 1 for r, c in IRR_WELLS)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: irr})
    # municipal wells: multi-aquifer wells open to layers 2 and 3
    pkd, cnd, perd = [], [], {}
    for i, (nm, (r, c)) in enumerate(MUNI.items()):
        assert f["idom"][r, c] == 1
        pkd.append((i, 0.75, float(f["bot3"][r, c]), float(f["top"][r, c]) - 40.0, "THIEM", 2, nm))
        cnd.append((i, 0, (1, r, c), float(f["bot1"][r, c]), float(f["bot2"][r, c]), 0.0, 0.0))
        cnd.append((i, 1, (2, r, c), float(f["bot2"][r, c]), float(f["bot3"][r, c]), 0.0, 0.0))
    for p in range(nper):
        year = 2015 + p
        perd[p] = [(i, "rate", round(MUNI_Q2015[nm] * muni_factor(year), 1)) for i, nm in enumerate(MUNI)]
    flopy.mf6.ModflowGwfmaw(gwf, boundnames=True, nmawwells=len(MUNI), packagedata=pkd, connectiondata=cnd, perioddata=perd)
    # CSUB: effective-stress formulation (the default), no-delay interbeds, specific gravities left at the program defaults
    pk, n = [], 0
    for k, (ib, ssv, sse, pc) in enumerate([(f["ib1"], 3.0e-4, 6.0e-6, 1.0), (f["ib2"], 1.2e-4, 3.0e-6, 1.0), (f["ib3"], 1.0e-4, 2.5e-6, 1.0)]):
        for r in range(NROW):
            for c in range(NCOL):
                if f["idom"][r, c] == 1:
                    pk.append((n, (k, r, c), "nodelay", pc, float(ib[r, c]), 1.0, ssv, sse, 0.42, 999.0, 999.0)); n += 1
    flopy.mf6.ModflowGwfcsub(gwf, ninterbeds=len(pk), cg_ske_cr=[0.0, 1.0e-6, 1.0e-6], cg_theta=[0.30, 0.30, 0.30], packagedata=pk,
                             gammaw=62.4, beta=2.2e-8)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="basin.hds", saverecord=[("HEAD", "LAST")], printrecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    return sim, f


if __name__ == "__main__":
    ws = os.path.join(OUT, "model")
    sim, f = build(ws)
    ok, _ = sim.run_simulation(silent=True)          # the handed-over model runs as delivered
    assert ok, open(os.path.join(ws, "mfsim.lst")).read()[-800:]
    hf = flopy.utils.HeadFile(os.path.join(ws, "basin.hds"))
    h0, h1 = hf.get_data(totim=hf.get_times()[0]), hf.get_data(totim=hf.get_times()[-1]); hf.close()
    act = f["idom"] == 1
    print("active cells per layer", int(act.sum()), "of", NROW * NCOL)
    print("2015 heads L1 %.1f..%.1f L2 %.1f..%.1f L3 %.1f..%.1f" % (h0[0][act].min(), h0[0][act].max(), h0[1][act].min(), h0[1][act].max(), h0[2][act].min(), h0[2][act].max()))
    print("2045 heads L1 %.1f..%.1f L2 %.1f..%.1f L3 %.1f..%.1f" % (h1[0][act].min(), h1[0][act].max(), h1[1][act].min(), h1[1][act].max(), h1[2][act].min(), h1[2][act].max()))
    print("max(h1 - top) 2015 %.1f ; min L1 sat thickness 2045 %.1f ; min(h2 - top of L2) 2045 %.1f" % ((h0[0] - f["top"])[act].max(), (h1[0] - f["bot1"])[act].min(), (h1[1] - f["bot1"])[act].min()))
    for fn in os.listdir(ws):
        if fn.endswith((".hds", ".cbc", ".lst", ".grb", ".bin", ".csv")):
            os.remove(os.path.join(ws, fn))
    # scenario B: drought of 2029-2036
    with open(os.path.join(OUT, "scenario_B.csv"), "w") as fh:
        fh.write("year,recharge_factor,irrigation_pumping_factor\n")
        for y in range(2026, 2046):
            d = 2029 <= y <= 2036
            fh.write(f"{y},{0.3 if d else 1.0},{1.5 if d else 1.0}\n")
    # scenario C: replacement wells for M-1 (planted problem: R-2 has easting and northing transposed)
    with open(os.path.join(OUT, "replacement_wells.csv"), "w") as fh:
        fh.write("well,easting_ft,northing_ft,layer,rate_acre_ft_per_yr\n")
        fh.write(f"R-1,{R_TRUE['R-1'][0]:.0f},{R_TRUE['R-1'][1]:.0f},1,{R_RATE_AFY:.0f}\n")
        fh.write(f"R-2,{R_TRUE['R-2'][1]:.0f},{R_TRUE['R-2'][0]:.0f},1,{R_RATE_AFY:.0f}\n")
    print("files:", sorted(os.listdir(ws)), "size MB %.2f" % (sum(os.path.getsize(os.path.join(dp, x)) for dp, _, fs in os.walk(OUT) for x in fs) / 1e6))
