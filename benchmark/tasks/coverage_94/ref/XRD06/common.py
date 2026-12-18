"""XRD06: model builder shared by make_inputs.py (plume history) and model.py (reference).

Pump, treat and re-inject for 1,4-dioxane: extraction well EW-1, 70 % of the pumped water goes back into the
aquifer through injection well IW-1 with its dioxane (MVR + MVT), 30 % leaves through the plant outfall.
Units: metres, days, ug/L (model mass = ug/L x m3 = mg).
"""
import os
import tempfile
from pathlib import Path

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NLAY, NROW, NCOL, DELTA = 3, 40, 70, 15.0
TOP, BOTM = 30.0, [20.0, 12.0, 0.0]
KH = [15.0, 5.0, 60.0]
KV_RATIO = 0.1
H_WEST, H_EAST = 34.0, 31.0
RCH = 0.0005
LF_ROWS, LF_COLS, LF_CONC = (14, 25), (8, 17), 300.0       # landfill footprint (1-based, inclusive), leachate ug/L
PORO = [0.25, 0.30, 0.22]
AL, ATH, ATV = 10.0, 1.0, 0.05
YEAR = 365.0
RADIUS = 0.15
WELLS = {                       # x, y (from the south-west corner), screen top, screen bottom
    "EW-1": (502.5, 292.5, 28.0, 14.0),
    "IW-1": (202.5, 292.5, 28.0, 14.0),
    "FW-2": (862.5, 292.5, 28.0, 14.0),
}
Q_FW = 5.0                      # m3/d
REINJ = 0.7


def tmp_base():
    d = os.environ.get("RD_TMP")
    return d if d and os.path.isdir(d) else tempfile.gettempdir()


def well_cells(name, wells=WELLS, refine=1, layers=None):
    x, y, st, sb = wells[name]
    if layers == "all":
        st, sb, layers = TOP, BOTM[-1], None
    delta = DELTA / refine
    i, j = int((NROW * DELTA - y) // delta), int(x // delta)
    tops = [TOP] + BOTM[:-1]
    out = []
    for k in range(NLAY):
        a, b = min(st, tops[k]), max(sb, BOTM[k])
        if a - b > 1e-9 and (layers is None or k + 1 in layers):
            out.append(((k, i, j), a, b))
    return out


def build(ws, periods, c0, q_ew_m3d, wells=WELLS, leachate=True, mover=True, mwt=True, remedy_wells=True, refine=1,
          dsp=None, scheme="TVD", xt3d_off=False, inj_layers=None, ew_layers=None, save_budget=True,
          prt_release=None, prt_period=None, prt_extend=True, prt_stop="zone", reinj=REINJ, kh=None, rch=RCH,
          leachate_cnc=False, rch_top_face=False, double_inject=False, zone_footprint=False):
    """periods: [(length_d, nstp)]; q_ew_m3d: extraction rate of EW-1 per period (m3/d, positive numbers).
    prt_release: list of (x, y, z) or None; particles are released at the start of stress period prt_period."""
    ws = Path(ws)
    r = refine
    nrow, ncol, delta = NROW * r, NCOL * r, DELTA / r
    kh = kh or KH
    sim = flopy.mf6.MFSimulation(sim_name="xrd06", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(periods), perioddata=[(p[0], p[1], 1.0) for p in periods], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=1e-6,
                               outer_maximum=300, inner_maximum=500, linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims, ["gwf"])
    grid = dict(nlay=NLAY, nrow=nrow, ncol=ncol, delr=delta, delc=delta, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfdis(gwf, length_units="meters", **grid)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=kh, k33=[v * KV_RATIO for v in kh], save_specific_discharge=True,
                            save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=H_WEST)
    chd = [((k, i, 0), H_WEST) for k in range(NLAY) for i in range(nrow)]
    chd += [((k, i, ncol - 1), H_EAST) for k in range(NLAY) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD")
    crch = np.zeros((nrow, ncol))
    if leachate and not leachate_cnc:
        crch[(LF_ROWS[0] - 1) * r:LF_ROWS[1] * r, (LF_COLS[0] - 1) * r:LF_COLS[1] * r] = LF_CONC
    assert (not leachate) or leachate_cnc or abs((crch > 0).sum() * delta * delta - 180.0 * 150.0) < 1e-6
    if rch_top_face:                 # check only: recharge assigned to the top face for particle tracking
        spd = [((0, i, j), rch, float(crch[i, j]), -1.0) for i in range(nrow) for j in range(ncol)]
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=spd, auxiliary=["CONCENTRATION", "IFLOWFACE"], pname="RCH")
    else:
        spd = [((0, i, j), rch, float(crch[i, j])) for i in range(nrow) for j in range(ncol)]
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=spd, auxiliary=["CONCENTRATION"], pname="RCH")
    # ---- wells (MAW, Thiem).  With the remedy: 0 = EW-1, 1 = IW-1, 2 = FW-2; history run: FW-2 only
    names = ["EW-1", "IW-1", "FW-2"] if remedy_wells else ["FW-2"]
    lay_sel = {"EW-1": ew_layers, "IW-1": inj_layers, "FW-2": None}
    pk, cn = [], []
    for n, nm in enumerate(names):
        cc = well_cells(nm, wells, r, lay_sel[nm])
        pk.append((n, RADIUS, wells[nm][3], H_WEST, "THIEM", len(cc)))
        cn += [(n, m, c, a, b, -999.0, -999.0) for m, (c, a, b) in enumerate(cc)]
    mper = {}
    for ip, q in enumerate(q_ew_m3d):
        if remedy_wells:
            mper[ip] = [(0, "RATE", -q), (1, "RATE", 0.0 if (mover and not double_inject) else reinj * q), (2, "RATE", -Q_FW)]
        else:
            mper[ip] = [(0, "RATE", -Q_FW)]
    mover = mover and remedy_wells
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=len(names), packagedata=pk, connectiondata=cn, perioddata=mper,
                            mover=mover, pname="MAW", save_flows=True, head_filerecord="gwf.maw.hds")
    if mover:
        flopy.mf6.ModflowGwfmvr(gwf, maxmvr=1, maxpackages=1, packages=[("MAW",)],
                                perioddata={0: [("MAW", 0, "MAW", 1, "FACTOR", reinj)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    # ---- transport
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=1e-6,
                                outer_maximum=300, inner_maximum=500, linear_acceleration="BICGSTAB")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **grid)
    flopy.mf6.ModflowGwtic(gwt, strt=np.repeat(np.repeat(c0, r, axis=1), r, axis=2))
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    d = dict(alh=AL, alv=AL, ath1=ATH, ath2=ATV, atv=ATV, diffc=0.0)
    d.update(dsp or {})
    flopy.mf6.ModflowGwtdsp(gwt, xt3d_off=xt3d_off, **{k: v for k, v in d.items() if v is not None})
    shape = (NLAY, nrow, ncol)
    flopy.mf6.ModflowGwtmst(gwt, porosity=np.ones(shape) * np.array(PORO)[:, None, None])
    flopy.mf6.ModflowGwtssm(gwt, sources=[("RCH", "AUX", "CONCENTRATION")])
    if mwt:
        flopy.mf6.ModflowGwtmwt(gwt, packagedata=[(n, 0.0) for n in range(len(names))], pname="MAW",
                                flow_package_name="MAW", save_flows=True, concentration_filerecord="gwt.mwt.ucn",
                                budget_filerecord="gwt.mwt.bud")
    if mover:
        flopy.mf6.ModflowGwtmvt(gwt)
    if leachate_cnc:
        cells = [((0, i, j), LF_CONC) for i in range((LF_ROWS[0] - 1) * r, LF_ROWS[1] * r)
                 for j in range((LF_COLS[0] - 1) * r, LF_COLS[1] * r)]
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=cells)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "ALL" if save_budget else "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    # ---- particles
    if prt_release:
        prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
        flopy.mf6.ModflowPrtdis(prt, **grid)
        izone = np.zeros(shape, dtype=int)
        for nm in names:
            if nm != "IW-1":
                for c, _, _ in well_cells(nm, wells, r, lay_sel[nm]):
                    if zone_footprint:           # comparison grids: all sub-cells of the 15 m cell of the request
                        i0, j0 = (c[1] // r) * r, (c[2] // r) * r
                        izone[c[0], i0:i0 + r, j0:j0 + r] = 1
                    else:
                        izone[c] = 1
        flopy.mf6.ModflowPrtmip(prt, porosity=np.ones(shape) * np.array(PORO)[:, None, None], izone=izone)
        tops = [TOP] + BOTM[:-1]
        rel = []
        for n, (x, y, z) in enumerate(prt_release):
            k = [kk for kk in range(NLAY) if BOTM[kk] <= z <= tops[kk]][0]
            rel.append((n, (k, int((NROW * DELTA - y) // delta), int(x // delta)), x, y, z))
        kw = dict(nreleasepts=len(rel), packagedata=rel, perioddata={prt_period: ["FIRST"]}, pname="PRP",
                  extend_tracking=prt_extend, exit_solve_tolerance=1e-7)
        if prt_stop == "zone":
            kw["istopzone"] = 1
        elif prt_stop == "weak":
            kw["stop_at_weak_sink"] = True
        flopy.mf6.ModflowPrtprp(prt, **kw)
        flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv", track_release=True, track_terminate=True)
        flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
        ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
        sim.register_solution_package(ems, ["prt"])
    return sim
