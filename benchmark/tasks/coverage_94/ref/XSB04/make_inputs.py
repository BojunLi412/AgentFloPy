"""XSB04: generates the handed-over model inputs/XSB04/model/ (a steady-state MODFLOW 6 flow model of the district)
and inputs/XSB04/clay_beds.csv (clay beds of layer 3 from the district's borehole interpretation).

Everything is synthetic with a fixed seed.  Units: metres, days.
Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python make_inputs.py
"""
import os, shutil
import numpy as np
import flopy
from scipy.ndimage import gaussian_filter

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, "..", "..", "inputs", "XSB04"))
NLAY, NROW, NCOL, DX = 3, 32, 44, 250.0
X0, Y0 = 402000.0, 5216000.0


def fields():
    rng = np.random.default_rng(404)
    def smooth(sig):
        f = gaussian_filter(rng.standard_normal((NROW, NCOL)), sig, mode="nearest")
        return (f - f.mean()) / f.std()
    xc = (np.arange(NCOL) + 0.5) * DX
    top = 69.0 - 6.0 * xc[None, :] / (NCOL * DX) + 0.6 * smooth(5.0)
    bot1 = top - 36.0 + 1.5 * smooth(6.0)                    # base of the alluvium
    clay = np.clip(9.0 + 2.0 * smooth(5.0), 6.0, 12.0)       # thickness of the confining clay
    bot2 = bot1 - clay
    bot3 = -52.0 + 1.0 * smooth(8.0)                         # base of the confined sand
    k1 = 10 ** (np.log10(12.0) + 0.22 * smooth(4.0))
    k3 = 10 ** (np.log10(4.5) + 0.28 * smooth(5.0))
    rch = np.full((NROW, NCOL), 1.0e-4)
    rch[6:22, 4:20] = 2.0e-4                                 # irrigated block
    # clay beds of layer 3: number of beds (2 or 3) and aggregate thickness (9 to 18 m)
    g = smooth(6.0)
    nbeds = np.where(g > 0.1, 3, 2)
    total = np.round(np.clip(13.5 + 3.0 * smooth(5.0), 9.0, 18.0), 1)
    return dict(top=np.round(top, 2), bot1=np.round(bot1, 2), bot2=np.round(bot2, 2), bot3=np.round(bot3, 2),
                k1=np.round(k1, 3), k3=np.round(k3, 3), rch=rch, nbeds=nbeds, total=total)


def river_cells(top):
    cells, col = [], 40
    rng = np.random.default_rng(7)
    for r in range(NROW):
        col = int(np.clip(col + rng.integers(-1, 2), 38, 42))
        stage = 56.0 - 2.0 * r / (NROW - 1)
        cells.append(((0, r, col), round(stage, 3), 400.0, round(stage - 2.5, 3)))
    return cells


EXISTING_WELLS = [((0, 5, 9), -700.0), ((0, 17, 14), -500.0), ((2, 9, 27), -1500.0), ((2, 24, 22), -1200.0),
                  ((2, 14, 34), -900.0), ((2, 27, 8), -1100.0)]


def build(ws):
    f = fields()
    shutil.rmtree(ws, ignore_errors=True)
    sim = flopy.mf6.MFSimulation(sim_name="district", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="days")
    # the district's calibration solver settings (fast, loose)
    flopy.mf6.ModflowIms(sim, print_option="summary", outer_dvclose=0.05, outer_maximum=100, inner_maximum=100,
                         inner_dvclose=0.05, rcloserecord=100.0, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="district", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DX, delc=DX, top=f["top"],
                            botm=[f["bot1"], f["bot2"], f["bot3"]], xorigin=X0, yorigin=Y0, length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=[f["k1"], 1.0e-3, f["k3"]], k33=[f["k1"] / 10.0, 1.5e-4, f["k3"] / 10.0])
    flopy.mf6.ModflowGwfic(gwf, strt=60.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1.0e-5, sy=0.14, steady_state={0: True})
    flopy.mf6.ModflowGwfrcha(gwf, recharge=f["rch"])
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data={0: river_cells(f["top"])})
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: [((2, r, 0), 61.0, 60.0) for r in range(NROW)]})
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: EXISTING_WELLS})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="district.hds", budget_filerecord="district.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    return sim, f


if __name__ == "__main__":
    ws = os.path.join(OUT, "model")
    sim, f = build(ws)
    ok, _ = sim.run_simulation(silent=True)          # check that the handed-over model runs as delivered
    assert ok
    h = flopy.utils.HeadFile(os.path.join(ws, "district.hds")).get_data()
    print("steady heads L1 %.2f..%.2f  L3 %.2f..%.2f ; top %.2f..%.2f ; L3 thickness %.1f..%.1f" % (
        h[0].min(), h[0].max(), h[2].min(), h[2].max(), f["top"].min(), f["top"].max(), (f["bot2"] - f["bot3"]).min(), (f["bot2"] - f["bot3"]).max()))
    print("max(head1 - top) %.2f" % (h[0] - f["top"]).max())
    print("L1 saturated thickness min %.1f ; head above L1 top anywhere: %s ; L3 head - L3 top min %.1f" % (
        (h[0] - f["bot1"]).min(), bool((h[0] > f["top"]).any()), (h[2] - f["bot2"]).min()))
    # remove run output: the solver receives input files only
    for fn in os.listdir(ws):
        if fn.endswith((".hds", ".cbc", ".lst", ".grb")):
            os.remove(os.path.join(ws, fn))
    with open(os.path.join(OUT, "clay_beds.csv"), "w") as fh:
        fh.write("row,col,n_beds,total_clay_m\n")
        for r in range(NROW):
            for c in range(NCOL):
                fh.write(f"{r + 1},{c + 1},{int(f['nbeds'][r, c])},{f['total'][r, c]:.1f}\n")
    assert (f["nbeds"] * f["total"]).max() < (f["bot2"] - f["bot3"]).min()   # the THICK = total slip stays silent
    print("max n_beds x total", (f["nbeds"] * f["total"]).max(), "files:", sorted(os.listdir(ws)))
    print("size MB", sum(os.path.getsize(os.path.join(dp, x)) for dp, _, fs in os.walk(OUT) for x in fs) / 1e6)
