"""XRD05: the site model as a function (used by make_inputs.py to write the handed-over model and to run the
plume history).  The reference (model.py) does NOT use build_flow: it loads the handed-over files.

Units: feet, days; concentrations ug/L.
"""
import os
import tempfile
from pathlib import Path

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NLAY, NROW, NCOL, DELTA = 4, 40, 50, 20.0
BOTM = [-2.0, -10.0, -22.0, -36.0]
WIN_ROWS, WIN_COLS = (18, 20), (22, 25)        # window in the silt (layer 2), 1-based inclusive
SRC_ROWS, SRC_COLS = (10, 12), (22, 25)        # former source in the upper sand (history run only)
OW = (15, 24)                                  # open borehole OW-3 (row, column)
EW = (24, 24)                                  # recovery well EW-1
SW = (34, 24)                                  # sentinel well SW-2 (upper gravel, layer 3)
REL_ROW, REL_Z = 21, -16.0
BG_COLS, BG_CONC = (18, 32), 15.0              # off-site benzene in the gravel inflow (ug/L)
PORO = [0.30, 0.40, 0.25, 0.25]
KD_L_PER_KG = [0.25, 1.0, 0.05, 0.05]
HALF_LIFE_D = 5.0 * 365.0
AL, ATH, ATV = 10.0, 1.0, 0.1


def tmp_base():
    d = os.environ.get("RD_TMP")
    return d if d and os.path.isdir(d) else tempfile.gettempdir()


def arrays():
    rng = np.random.default_rng(55)
    x = (np.arange(NCOL) + 0.5) * DELTA
    y = NROW * DELTA - (np.arange(NROW) + 0.5) * DELTA
    X, Y = np.meshgrid(x, y)

    def field(sig, lx, ly):
        f = np.zeros_like(X)
        for _ in range(30):
            f += np.cos(2 * np.pi * (rng.normal(0, 1 / lx) * X + rng.normal(0, 1 / ly) * Y) + rng.uniform(0, 2 * np.pi))
        return sig * f / np.sqrt(15.0)
    top = np.round(18.0 + 4.0 * Y / (NROW * DELTA), 2)
    k = np.zeros((NLAY, NROW, NCOL))
    k33 = np.zeros((NLAY, NROW, NCOL))
    k[0] = np.round(30.0 * np.exp(field(0.30, 250.0, 200.0)), 2)
    k[1] = 0.05
    k[2] = np.round(120.0 * np.exp(field(0.15, 300.0, 300.0)), 1)
    k[3] = np.round(400.0 * np.exp(field(0.10, 400.0, 400.0)), 1)
    k33[0], k33[2], k33[3] = np.round(k[0] / 10, 3), np.round(k[2] / 10, 2), np.round(k[3] / 10, 2)
    k33[1] = 0.005
    win = (slice(WIN_ROWS[0] - 1, WIN_ROWS[1]), slice(WIN_COLS[0] - 1, WIN_COLS[1]))
    k[1][win], k33[1][win] = 8.0, 0.8
    k[1][38:40, :], k33[1][38:40, :] = 100.0, 10.0         # the river has cut through the silt into the gravel
    k[0][38:40, :], k33[0][38:40, :] = 100.0, 10.0         # coarse channel deposits under the river
    rch = np.full((NROW, NCOL), 0.002)
    rch[9:30, 14:35] = 0.0005                              # paved yard
    return top, k, k33, rch


def build_flow(ws, periods=None, ghb_conc=False, refine=1, well_subcells='all'):
    """The calibrated flow model as handed over (one steady stress period of 1 day).
    refine=2 halves the cell size (verification only): boundary conductances are split over the sub-cells and
    the open borehole is connected to the four sub-cells of its cell."""
    top, k, k33, rch = arrays()
    r = refine
    up = (lambda a: np.repeat(np.repeat(a, r, axis=-2), r, axis=-1))
    top, k, k33, rch = up(top), up(k), up(k33), up(rch)
    nrow, ncol, delta = NROW * r, NCOL * r, DELTA / r
    sim = flopy.mf6.MFSimulation(sim_name="site", sim_ws=str(ws), exe_name=MF6)
    periods = periods or [(1.0, 1)]
    flopy.mf6.ModflowTdis(sim, nper=len(periods), perioddata=[(p[0], p[1], 1.0) for p in periods], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="site", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="site.ims", outer_dvclose=1e-6, inner_dvclose=1e-7,
                               rcloserecord=1e-3, outer_maximum=200, inner_maximum=500,
                               linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims, ["site"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=nrow, ncol=ncol, delr=delta, delc=delta, top=top, botm=BOTM,
                            length_units="feet")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0, 0], k=k, k33=k33, save_specific_discharge=True,
                            save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    x = (np.arange(NCOL) + 0.5) * DELTA
    ghb = []
    for j in range(ncol):
        j0 = j // r
        bg = BG_CONC if (ghb_conc and BG_COLS[0] <= j0 + 1 <= BG_COLS[1]) else 0.0
        rec = [((0, 0, j), round(12.0 + 0.4 * np.sin(x[j0] / 300.0), 3), 300.0 / r),
               ((2, 0, j), 9.4, 6000.0 / r), ((3, 0, j), 9.4, 20000.0 / r)]
        ghb += [q + ((bg if q[0][0] >= 2 else 0.0),) for q in rec] if ghb_conc else rec
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, pname="GHB", auxiliary=["CONCENTRATION"] if ghb_conc else None)
    riv = [((0, i, j), 4.0, 8000.0 / r / r, 1.0) for i in range(38 * r, 40 * r) for j in range(ncol)]
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv, pname="RIV")
    flopy.mf6.ModflowGwfrcha(gwf, recharge=rch, pname="RCH")
    hfb = [((kk, 38 * r - 1, j), (kk, 38 * r, j), 1.0e-5) for kk in (0, 1) for j in range(5 * r, 45 * r)]
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=hfb, pname="HFB")
    i, j = OW[0] - 1, OW[1] - 1
    sub = [(i * r + a, j * r + b) for a in range(r) for b in range(r)]
    if well_subcells == 'one':
        sub = sub[:1]
    con = [(0, n, (0, ii, jj), 8.0, -2.0, -999.0, -999.0) for n, (ii, jj) in enumerate(sub)]
    con += [(0, len(sub) + n, (2, ii, jj), -10.0, -22.0, -999.0, -999.0) for n, (ii, jj) in enumerate(sub)]
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=[(0, 0.33, -22.0, 10.0, "THIEM", len(con))],
                            connectiondata=con, perioddata={0: [(0, "RATE", 0.0)]}, pname="MAW", save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="site.hds", budget_filerecord="site.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim


def add_transport(sim, c0, source_cnc=None):
    """History run only: transport on top of build_flow(ghb_conc=True)."""
    top, k, k33, rch = arrays()
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=1e-6,
                                outer_maximum=100, inner_maximum=500, linear_acceleration="BICGSTAB")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DELTA, delc=DELTA, top=top, botm=BOTM)
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, alv=AL, ath1=ATH, ath2=ATV, atv=ATV, diffc=0.0)
    lam = np.log(2.0) / HALF_LIFE_D
    shape = (NLAY, NROW, NCOL)
    poro = np.ones(shape) * np.array(PORO)[:, None, None]
    # Kd in L/kg = cm3/g; with the bulk density in g/cm3 the product is dimensionless: use rho_b = 1.7, Kd as given
    flopy.mf6.ModflowGwtmst(gwt, porosity=poro, sorption="LINEAR", bulk_density=1.7,
                            distcoef=np.ones(shape) * np.array(KD_L_PER_KG)[:, None, None],
                            first_order_decay=True, decay=lam, decay_sorbed=0.0)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("GHB", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtmwt(gwt, packagedata=[(0, 0.0)], pname="MAW", flow_package_name="MAW", save_flows=True)
    if source_cnc:
        cells = [((0, i, j), source_cnc) for i in range(SRC_ROWS[0] - 1, SRC_ROWS[1])
                 for j in range(SRC_COLS[0] - 1, SRC_COLS[1])]
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=cells)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="site", exgmnameb="gwt")
    return gwt
