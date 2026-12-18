"""XRD04: shared model builder (used by make_inputs.py for the plume history and by model.py for the reference).

Units: metres, days; concentrations in ug/L (model mass = ug/L x m3 = mg).
Dual-porosity rock: MF6 wants per-domain properties (see evidence/ist_conventions.py):
    volfrac f     = volume of the immobile domain per bulk volume           (any 0 < f < 1 gives the same physics
                                                                            if the three values below follow it)
    MST porosity  = theta_fracture(bulk) / (1 - f)
    IST porosity  = theta_matrix(bulk)   / f
    IST bulk_density = rho_b(bulk) / f
"""
import os
import tempfile
from pathlib import Path

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NROW, NCOL, DELTA = 60, 100, 10.0
TOP, BOT = 60.0, 30.0                 # m above datum: 30 m of sandstone, confined
H_WEST, H_EAST = 76.0, 72.0           # m
YEAR = 365.25
TH_F, TH_M = 0.008, 0.22              # fracture and matrix porosity, both per bulk volume of rock
RHOB = 2100.0                         # kg/m3 dry bulk density of the rock
KD = 0.10e-3                          # 0.10 L/kg -> m3/kg (matrix only)
ZETA = 0.005 / YEAR                   # 0.005 per year -> per day
AL, AT = 10.0, 1.0


def tmp_base():
    d = os.environ.get("RD_TMP")
    return d if d and os.path.isdir(d) else tempfile.gettempdir()


def k_field():
    """Bulk hydraulic conductivity of the fractured rock in m/s, array (NROW, NCOL), row 1 = north."""
    rng = np.random.default_rng(404)
    x = (np.arange(NCOL) + 0.5) * DELTA
    y = NROW * DELTA - (np.arange(NROW) + 0.5) * DELTA
    X, Y = np.meshgrid(x, y)
    f = np.zeros_like(X)
    for _ in range(30):
        kx, ky = rng.normal(0, 1 / 180.0), rng.normal(0, 1 / 120.0)
        f += np.cos(2 * np.pi * (kx * X + ky * Y) + rng.uniform(0, 2 * np.pi))
    f = 0.45 * f / np.sqrt(15.0)
    k = 1.0e-5 * np.exp(f)
    # a more fractured belt running WSW-ENE through the southern half
    belt = np.exp(-((Y - (170.0 + 0.12 * X)) / 45.0) ** 2)
    k = k * (1.0 + 1.5 * belt)
    return np.array([[float(f"{v:.3e}") for v in row] for row in k])


def build(ws, k_mps, periods, c0, cim0=None, wells=None, cnc=None, f_im=0.992, scheme="TVD",
          th_f=TH_F, th_m=TH_M, rhob=RHOB, kd=KD, zeta=ZETA, mst_poro=None, ist_poro=None, ist_rhob=None,
          ist_sorption=True, mst_kd=0.0, set_cim=True, refine=1, save_every=1, xt3d_off=False):
    """periods: list of (length_d, nstp); wells: {iper: [((row, col) 0-based, rate m3/d <0 pumping), ...]};
    cnc: {iper: [((row, col), conc), ...]}.  Arrays are (NROW, NCOL)."""
    ws = Path(ws)
    r = refine
    nrow, ncol, delta = NROW * r, NCOL * r, DELTA / r
    up = (lambda a: np.repeat(np.repeat(np.asarray(a, dtype=float), r, axis=0), r, axis=1))
    sim = flopy.mf6.MFSimulation(sim_name="xrd04", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(periods), perioddata=[(p[0], p[1], 1.0) for p in periods], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=1e-6,
                               outer_maximum=100, inner_maximum=500, linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=delta, delc=delta, top=TOP, botm=BOT,
                            length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=up(k_mps) * 86400.0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_WEST)
    chd = [((0, i, 0), H_WEST) for i in range(nrow)] + [((0, i, ncol - 1), H_EAST) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD")
    if wells:
        spd = {}
        for ip in sorted(wells):                      # a period that is not listed keeps the previous rates (MF6)
            lst = []
            for (i, j), q in wells.get(ip, []):
                lst += [((0, i * r + a, j * r + b), q / r / r) for a in range(r) for b in range(r)]
            spd[ip] = lst
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=spd, pname="EW")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=1e-6,
                                outer_maximum=100, inner_maximum=500, linear_acceleration="BICGSTAB")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=nrow, ncol=ncol, delr=delta, delc=delta, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwtic(gwt, strt=up(c0))
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, diffc=0.0, xt3d_off=xt3d_off)
    mp = mst_poro if mst_poro is not None else th_f / (1.0 - f_im)
    ip_ = ist_poro if ist_poro is not None else th_m / f_im
    ir = ist_rhob if ist_rhob is not None else rhob / f_im
    # sorption must be switched on in MST as well (same isotherm), here with Kd = 0 in the fractures
    if ist_sorption or mst_kd > 0:
        flopy.mf6.ModflowGwtmst(gwt, porosity=mp, sorption="LINEAR", bulk_density=rhob, distcoef=mst_kd)
    else:
        flopy.mf6.ModflowGwtmst(gwt, porosity=mp)
    kw = dict(porosity=ip_, volfrac=f_im, zetaim=zeta, cim_filerecord="gwt.cim", budget_filerecord="gwt.ist.cbc",
              save_flows=True)
    if set_cim:
        kw["cim"] = up(c0 if cim0 is None else cim0)
    if ist_sorption:
        kw.update(sorption="LINEAR", bulk_density=ir, distcoef=kd)
    flopy.mf6.ModflowGwtist(gwt, **kw)
    if cnc:
        spd = {ip: [((0, i * r + a, j * r + b), c) for (i, j), c in v for a in range(r) for b in range(r)]
               for ip, v in cnc.items()}
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=spd, pname="CNC")
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "FREQUENCY", save_every), ("CONCENTRATION", "LAST"),
                                       ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    return sim
