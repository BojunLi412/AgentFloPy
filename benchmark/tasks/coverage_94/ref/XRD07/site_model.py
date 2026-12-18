"""XRD07: the nested-grid (DISU) flow model with ghost-node correction, as a function.  Used by make_inputs.py to
write the handed-over model and to run the plume history, and by verify.py for comparison grids.
The reference (model.py) loads the handed-over files instead.

Units: metres and SECONDS (as in the handed-over model); concentrations ug/L.
"""
import os
import shutil
import tempfile
from pathlib import Path

import numpy as np
import flopy
from flopy.discretization import StructuredGrid
from flopy.utils.gridgen import Gridgen

BIN = "/opt/agentflopy/envs/flopy/bin"
MF6 = f"{BIN}/mf6"
LX, LY, D0 = 2400.0, 1600.0, 80.0
TOP, BOTM = 50.0, [35.0, 15.0]
BOX_FINE = (880.0, 560.0, 1680.0, 1040.0)        # 20 m cells
BOX_MID = (720.0, 400.0, 1840.0, 1200.0)         # 40 m cells
H_WEST, RIV_STAGE = 47.0, 43.0
RIV_COND_PER_M = 2.0e-4                          # m2/s per metre of river
RIV_BOT = 40.0
YEAR_S = 365.25 * 86400.0
RCH = 0.250 / YEAR_S                             # 250 mm/yr in m/s


def tmp_base():
    d = os.environ.get("RD_TMP")
    return d if d and os.path.isdir(d) else tempfile.gettempdir()


def box(b):
    x0, y0, x1, y1 = b
    return [[[(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]]]


def k_fields(x, y, lay):
    """Horizontal K in m/s at (x, y) of layer lay (0 or 1); deterministic."""
    rng = np.random.default_rng(707 + lay)
    f = np.zeros_like(x)
    for _ in range(30):
        f += np.cos(2 * np.pi * (rng.normal(0, 1 / 500.0) * x + rng.normal(0, 1 / 350.0) * y) + rng.uniform(0, 2 * np.pi))
    f = 0.30 * f / np.sqrt(15.0)
    return (3.0e-4 if lay == 0 else 8.0e-4) * np.exp(f)


def grid(levels=(1, 2), uniform=None):
    """DISU grid properties from gridgen.  levels: quadtree levels of BOX_MID and BOX_FINE; uniform=n makes a
    uniform grid refined n times (comparison only)."""
    tmp = tempfile.mkdtemp(prefix="xrd07gg_", dir=tmp_base())
    ncol, nrow = int(LX / D0), int(LY / D0)
    sg = StructuredGrid(delc=np.full(nrow, D0), delr=np.full(ncol, D0), top=np.full((nrow, ncol), TOP),
                        botm=np.array([np.full((nrow, ncol), b) for b in BOTM]), nlay=2)
    g = Gridgen(sg, model_ws=tmp, exe_name=f"{BIN}/gridgen")
    if uniform:
        g.add_refinement_features(box((0.0, 0.0, LX, LY)), "polygon", uniform, [0, 1])
    else:
        g.add_refinement_features(box(BOX_MID), "polygon", levels[0], [0, 1])
        g.add_refinement_features(box(BOX_FINE), "polygon", levels[1], [0, 1])
    g.build(verbose=False)
    gp = g.get_gridprops_disu6()
    shutil.rmtree(tmp, ignore_errors=True)
    return gp


def geometry(gp):
    nodes = gp["nodes"]
    c2 = gp["cell2d"]
    xc = np.array([c[1] for c in c2])
    yc = np.array([c[2] for c in c2])
    vx = np.array([v[1] for v in gp["vertices"]])
    vy = np.array([v[2] for v in gp["vertices"]])
    xmin = np.array([vx[list(c[4:4 + c[3]])].min() for c in c2])
    xmax = np.array([vx[list(c[4:4 + c[3]])].max() for c in c2])
    ymin = np.array([vy[list(c[4:4 + c[3]])].min() for c in c2])
    ymax = np.array([vy[list(c[4:4 + c[3]])].max() for c in c2])
    npl = nodes // 2
    lay = (np.arange(nodes) >= npl).astype(int)
    return dict(nodes=nodes, npl=npl, xc=xc, yc=yc, xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax, lay=lay,
                w=xmax - xmin)


def gnc_data(gp, geo):
    """Ghost nodes for every horizontal connection between a coarse cell n and a fine cell m (2:1 interfaces).
    The ghost node lies in n opposite the centre of m; its head is interpolated between n and the neighbour j of n
    of the same size on that side: alpha = offset / distance(n, j) = 0.25.  No entry if such a j does not exist."""
    iac, ja, ihc = np.array(gp["iac"]), np.array(gp["ja"]), np.array(gp["ihc"])
    ia = np.concatenate([[0], np.cumsum(iac)])
    w, xc, yc = geo["w"], geo["xc"], geo["yc"]
    out = []
    for n in range(geo["nodes"]):
        for p in range(ia[n] + 1, ia[n + 1]):
            m = ja[p]
            if ihc[p] == 0 or w[m] > w[n] - 1e-6:
                continue                                           # vertical, or m is not finer than n
            along_x = abs(yc[m] - yc[n]) > abs(xc[m] - xc[n]) * 0 and abs(geo["xmin"][m] - geo["xmax"][n]) > 1e-6 \
                and abs(geo["xmax"][m] - geo["xmin"][n]) > 1e-6     # face is horizontal (parallel to x)
            off = (xc[m] - xc[n]) if along_x else (yc[m] - yc[n])  # offset of m's centre along the face
            j = None
            for q in range(ia[n] + 1, ia[n + 1]):
                c = ja[q]
                if ihc[q] == 0 or abs(w[c] - w[n]) > 1e-6:
                    continue
                d = (xc[c] - xc[n], yc[c] - yc[n])
                if along_x and abs(d[1]) < 1e-6 and d[0] * off > 0:
                    j = c
                if (not along_x) and abs(d[0]) < 1e-6 and d[1] * off > 0:
                    j = c
            if j is not None:
                out.append((int(n), int(m), int(j), abs(off) / w[n]))
    return out


def build_flow(ws, gp=None, gnc=True, periods=None, rch_conc=None, tight=True):
    """Steady flow model.  rch_conc: None, or dict {iper: array(nodes per layer)} of leachate concentration (history)."""
    gp = gp or grid()
    geo = geometry(gp)
    nodes, npl = geo["nodes"], geo["npl"]
    sim = flopy.mf6.MFSimulation(sim_name="valley", sim_ws=str(ws), exe_name=MF6)
    periods = periods or [(86400.0, 1)]
    flopy.mf6.ModflowTdis(sim, nper=len(periods), perioddata=[(p[0], p[1], 1.0) for p in periods], time_units="seconds")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="valley", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="valley.ims", outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=1e-10,
                               outer_maximum=200, inner_maximum=500, linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims, ["valley"])
    flopy.mf6.ModflowGwfdisu(gwf, length_units="meters", **gp)
    k = np.empty(nodes)
    for lay in (0, 1):
        s = geo["lay"] == lay
        k[s] = k_fields(geo["xc"][s], geo["yc"][s], lay)
    k = np.array([float(f"{v:.4e}") for v in k])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1] * npl + [0] * npl, k=k, k33=k / 10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=H_WEST)
    west = np.where(geo["xmin"] < 1e-6)[0]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((int(n),), H_WEST) for n in west], pname="CHD")
    east = np.where((geo["xmax"] > LX - 1e-6) & (geo["lay"] == 0))[0]
    riv = [((int(n),), RIV_STAGE, RIV_COND_PER_M * (geo["ymax"][n] - geo["ymin"][n]), RIV_BOT) for n in east]
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv, pname="RIV")
    top = np.where(geo["lay"] == 0)[0]
    if rch_conc is None:
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[((int(n),), RCH) for n in top], pname="RCH")
    else:
        spd = {ip: [((int(n),), RCH, float(c[n])) for n in top] for ip, c in rch_conc.items()}
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=spd, auxiliary=["CONCENTRATION"], pname="RCH")
    if gnc:
        gd = gnc_data(gp, geo)
        flopy.mf6.ModflowGwfgnc(gwf, numgnc=len(gd), numalphaj=1,
                                gncdata=[((n,), (m,), (j,), a) for n, m, j, a in gd], pname="GNC")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="valley.hds", budget_filerecord="valley.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    return sim, gp, geo


# ---------------------------------------------------------------- transport (history run only)
SRC_BOX = (980.0, 780.0, 1040.0, 820.0)          # residual-source footprint (x0, y0, x1, y1): six 20 m cells
PORO = 0.25
RHOB_KG_L, KD_L_KG = 1.7, 0.20                   # R = 1 + 1.7 * 0.20 / 0.25 = 2.36
HALF_LIFE_S = 3.0 * YEAR_S
AL, ATH, ATV = 8.0, 0.8, 0.05


def footprint(geo, b=SRC_BOX):
    return np.where((geo["lay"] == 0) & (geo["xc"] > b[0]) & (geo["xc"] < b[2]) & (geo["yc"] > b[1]) & (geo["yc"] < b[3]))[0]


def add_transport(sim, gp, c0, scheme="TVD", xt3d_off=False, nsave="LAST"):
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=1e-12,
                                outer_maximum=100, inner_maximum=500, linear_acceleration="BICGSTAB")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdisu(gwt, **gp)
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, alv=AL, ath1=ATH, ath2=ATV, atv=ATV, diffc=0.0, xt3d_off=xt3d_off)
    lam = np.log(2.0) / HALF_LIFE_S
    flopy.mf6.ModflowGwtmst(gwt, porosity=PORO, sorption="LINEAR", bulk_density=RHOB_KG_L, distcoef=KD_L_KG,
                            first_order_decay=True, decay=lam, decay_sorbed=lam)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("RCH", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", nsave), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="valley", exgmnameb="gwt")
    return gwt
