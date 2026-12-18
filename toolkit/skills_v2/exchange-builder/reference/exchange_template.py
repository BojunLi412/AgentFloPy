"""Verified multi-model template: GWF-GWF, GWT-GWT and GWE-GWE exchanges (MF6 6.8.1, flopy 3.11.0).
Copy and edit; do not import.

Units: meters and DAYS throughout (K in m/d, Q in m3/d, recharge in m/d, CND conductivities in J/d/m/C).
Several models in ONE simulation, joined by exchanges: each model has its own grid, its own name,
list, head/concentration, budget and binary grid (.grb) file. An exchange row is
    cellid in model 1, cellid in model 2, IHC, CL1, CL2, HWVA [, aux ...] [, boundname]
with model 1 = exgmnamea. IHC 1 = horizontal (HWVA = face WIDTH), 0 = vertical (HWVA = AREA);
CL1/CL2 = distance from each cell centre to the shared face.

Modes (see SKILL.md decision table):
  "split"      one 2-layer 20 x 30 domain split at column 15 into gwf_w + gwf_e (GWF-GWF), with WS/ref the
               same domain as ONE model: heads equal to solver tolerance (--xt3d: XT3D on the exchange)
  "lgr"        flopy Lgr parent (21 x 21 x 100 m) + child (35 x 35 x 20 m, ncpp 5) around a pumping well;
               --exchange plain|gnc|xt3d; --field well (Thiem) | linear (uniform gradient, exact answer);
               WS/ref = a uniformly fine (20 m) single model
  "transport"  split + GWT in each part (GWT-GWT mirrors GWF-GWF): an initial plume crosses the interface;
               WS/ref = the single GWF + GWT model
  "gwe"        split + GWE in each part (GWE-GWE): a warm block crosses the interface; WS/ref single model
  "splitter"   the single GWF + GWT model of WS/ref cut by flopy Mf6Splitter.split_multi_model into WS

Run:   python exchange_template.py --mode split --ws /path/to/ws --exe /path/to/mf6
Check: python skills_v2/tools/check_all.py WS     (or skills_v2/exchange-builder/scripts/check_exchange.py WS
       --ref WS/ref; options in SKILL.md section 3)
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import flopy
import numpy as np

SIM = "sim"

# ---------------------------------------------------------------- split / transport / gwe inputs (m, d)
S_NLAY, S_NROW, S_NCOL, S_D = 2, 20, 30, 50.0
S_SPLIT = 15                                    # columns 0..14 -> west model, 15..29 -> east model
S_TOP, S_BOTM = 20.0, [10.0, 0.0]
S_K, S_K33 = [50.0, 20.0], [5.0, 2.0]
S_LENS = (0, slice(4, 8), slice(11, 19), 5.0)   # low-K lens crossing the interface (layer, rows, cols, K)
S_HL, S_HR, S_RCH = 25.0, 22.0, 2e-4            # CHD west / east column (both layers), recharge
S_WELL, S_Q = (1, 10, 22), -800.0               # pumping well in the east part (layer 2)
S_POR, S_AL, S_AT, S_DIFFC = 0.25, 20.0, 2.0, 1e-9 * 86400   # porosity, alpha_L/T (m), diffc (m2/d)
S_PLUME = (slice(8, 12), slice(7, 11), 100.0)   # initial plume / warm block: rows, cols, value (both layers)
S_PERLEN, S_NSTP = 3000.0, 150                  # transport run
S_T0 = 10.0                                     # gwe background temperature (C); block = S_PLUME value / 4
S_KTW, S_KTS = 0.58 * 86400, 2.5 * 86400        # thermal conductivity water / solid, J/d/m/C (W/m/C x 86400)
S_CPS, S_RHOS = 840.0, 2650.0

# ---------------------------------------------------------------- lgr inputs
P_N, P_D, P_TOP, P_BOT = 21, 100.0, 10.0, 0.0   # parent 21 x 21 cells of 100 m, 1 layer, T = K * 10
P_REF = (7, 13)                                 # parent rows/cols 7..13 replaced by the child
NCPP = 5                                        # child cells per parent cell (odd: well at a common centre)
K, H0, Q_WELL = 10.0, 20.0, -500.0
GRAD = (-0.002, -0.001)                         # linear field: h = H0 + gx x + gy y
WELL_XY = (1050.0, 1050.0)
F_D, F_X0 = 20.0, 40.0                          # fine twin: 20 m cells from x = 40 to 2060 (CHD on the
F_N = 101                                       # parent CHD cell centres at 50 and 2050 m)


# ------------------------------------------------------------------ helpers
def add_ims(sim, solver_models, complex_=False, name="ims"):
    """One IMS for all coupled models of one type.
    PITFALL: the two models of an exchange must be in the SAME solution (one IMS listing both); in two
    IMS MF6 stops: "connected in a GWF exchange but they are in different solutions" (P11).
    PITFALL: GNC on the exchange makes the matrix non-symmetric: BICGSTAB, else MF6 stops (P14)."""
    ims = flopy.mf6.ModflowIms(sim, print_option="SUMMARY", complexity="COMPLEX" if complex_ else "SIMPLE",
                               outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=[1e-8, "STRICT"],
                               outer_maximum=200, inner_maximum=500,
                               linear_acceleration="BICGSTAB" if complex_ else "CG",
                               filename=f"{name}.ims", pname=name)
    sim.register_ims_package(ims, solver_models)
    return ims


def gwf_model(sim, name, nrow, ncol, delr, delc, top, botm, k, k33, idomain=None, xorigin=0.0, yorigin=0.0,
              xt3d=False):
    """GWF model with DIS, NPF, IC, OC. PITFALL: give every child/part its true xorigin/yorigin: MF6 does
    not use them (heads identical), but the grb carries them and every reader (mf6_read, plots,
    check_exchange geometry) places the model by them; a part left at (0, 0) lies on top of its
    neighbour (P9). save_specific_discharge needs aux ANGLDEGX on every GWF-GWF exchange (P12)."""
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name, save_flows=True)
    nlay = len(np.atleast_1d(botm)) if np.ndim(botm) <= 1 else np.shape(botm)[0]
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=top, botm=botm,
                            idomain=1 if idomain is None else idomain, xorigin=xorigin, yorigin=yorigin)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k33, save_specific_discharge=True, save_saturation=True,
                            xt3doptions=True if xt3d else None)
    flopy.mf6.ModflowGwfic(gwf, strt=H0 if name.startswith(("gwf_p", "gwf_c", "fine")) else 0.5 * (S_HL + S_HR))
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{name}.hds", budget_filerecord=f"{name}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    return gwf


def run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        print("\n".join(buff[-30:]))
        raise SystemExit(f"MF6 did not terminate normally in {sim.sim_path}")
    return sim


# ---- split: one domain as one model (ref) or as west + east models ------------------------------------
def split_arrays():
    k = np.empty((S_NLAY, S_NROW, S_NCOL))
    for l in range(S_NLAY):
        k[l] = S_K[l]
    lk, rows, cols, kv = S_LENS
    k[lk, rows, cols] = kv
    k33 = np.empty_like(k)
    for l in range(S_NLAY):
        k33[l] = S_K33[l]
    return k, k33


def split_exchangedata(swap=False):
    """GWF-GWF rows between west column S_SPLIT-1 and east column 0, every layer and row.
    PITFALL: cellid of model 1 (exgmnamea) FIRST. Swapped, the rows are still valid cells of both
    models (same shape) and MF6 runs: the wrong cells are joined (SKILL.md P1).
    PITFALL: HWVA is the face WIDTH (delc) for IHC=1, not width x thickness; MF6 takes the thickness
    from TOP/BOTM (P2). aux ANGLDEGX = outward normal of model 1's face (0 = east), CDIST = centre distance."""
    rows = []
    for k in range(S_NLAY):
        for i in range(S_NROW):
            c1, c2 = (k, i, S_SPLIT - 1), (k, i, 0)
            if swap:
                c1, c2 = c2, c1
            rows.append([c1, c2, 1, 0.5 * S_D, 0.5 * S_D, S_D, 0.0, S_D, f"if_{k + 1}_{i + 1}"])
    return rows


def build_split(ws, exe, *, split=True, transport=None, xt3d=False, edit_exg=None, swap=False,
                separate_ims=False, no_tr_exchange=False, tr_adv_scheme="TVD", models_order="we"):
    """split=False: the whole domain as one model 'gwf' (+ 'gwt'/'gwe'): the reference.
    transport: None, "gwt" or "gwe". Test switches (negative controls): edit_exg(rows) -> rows,
    swap (cellid order), separate_ims, no_tr_exchange, tr_adv_scheme of the GWT/GWE exchange."""
    ws = Path(ws)
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    nstp = S_NSTP if transport else 1
    perlen = S_PERLEN if transport else 1.0
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, nstp, 1.0)], time_units="DAYS")
    k, k33 = split_arrays()
    parts = {"gwf": (0, S_NCOL)} if not split else {"gwf_w": (0, S_SPLIT), "gwf_e": (S_SPLIT, S_NCOL)}
    if split and models_order == "ew":
        parts = dict(reversed(list(parts.items())))
    gwfs = {}
    for name, (c0, c1) in parts.items():
        nc = c1 - c0
        gwf = gwf_model(sim, name, S_NROW, nc, S_D, S_D, S_TOP, S_BOTM, k[:, :, c0:c1], k33[:, :, c0:c1],
                        xorigin=c0 * S_D)
        chd = []
        for l in range(S_NLAY):
            for i in range(S_NROW):
                if c0 == 0:
                    chd.append([(l, i, 0), S_HL, S_T0 if transport == "gwe" else 0.0])
                if c1 == S_NCOL:
                    chd.append([(l, i, nc - 1), S_HR, S_T0 if transport == "gwe" else 0.0])
        aux = ["TEMPERATURE" if transport == "gwe" else "CONCENTRATION"]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=aux, pname="CHD-1")
        flopy.mf6.ModflowGwfrcha(gwf, recharge=S_RCH, auxiliary=aux,
                                 aux={0: [S_T0 if transport == "gwe" else 0.0]}, pname="RCH-1")
        lw, iw, jw = S_WELL
        if c0 <= jw < c1:
            flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(lw, iw, jw - c0), S_Q]], pname="WEL-1")
        gwfs[name] = gwf
    names = list(gwfs)
    if split:
        w, e = "gwf_w", "gwf_e"
        rows = split_exchangedata(swap)
        if edit_exg:
            rows = edit_exg(rows)
        # PITFALL: exgmnamea/exgmnameb name the models of cellidm1/cellidm2 (P1); a misspelled name stops MF6 (P16).
        # save_flows=True writes each row's flow to both models' budget files (check_exchange needs it).
        flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea=w, exgmnameb=e, nexg=len(rows),
                                exchangedata=rows, auxiliary=["ANGLDEGX", "CDIST"], boundnames=True,
                                xt3d=True if xt3d else None, print_flows=True, save_flows=True,
                                filename="split.gwfgwf", pname="split")
    if separate_ims and split:
        add_ims(sim, [names[0]], xt3d, name="ims_a")
        add_ims(sim, [names[1]], xt3d, name="ims_b")
    else:
        add_ims(sim, names, xt3d, name="ims_gwf")
    if transport:
        add_transport(sim, gwfs, transport, split, no_tr_exchange, tr_adv_scheme)
    return sim


def add_transport(sim, gwfs, kind, split, no_tr_exchange, adv_scheme):
    """A GWT (or GWE) model on the same grid as each GWF model, coupled by GWF6-GWT6 (GWF6-GWE6), and a
    GWT6-GWT6 (GWE6-GWE6) exchange that MIRRORS the GWF-GWF one.
    PITFALL: without the transport exchange MF6 runs normally with 0 % budget error, but no solute
    crosses the interface: it piles up upstream (C 340 from 100) (P5).
    PITFALL: the transport exchange has its own ADV scheme (adv_scheme, default UPSTREAM) and DSP/CND
    XT3D switches; set them as in the models: UPSTREAM next to TVD models, max |dC| 5.3 of 64 (P6).
    PITFALL: its rows must equal the GWF-GWF rows in value and order, and gwfmodelname1/2 follow
    exgmnamea/b, else MF6 stops: "Cannot find GWF-GWF exchange when connecting GWT model" (P15)."""
    tmods = {}
    for gname, gwf in gwfs.items():
        tname = gname.replace("gwf", kind)
        dis = gwf.dis
        nc = dis.ncol.get_data()
        c0 = int(round(dis.xorigin.get_data() / S_D))
        if kind == "gwt":
            m = flopy.mf6.ModflowGwt(sim, modelname=tname, save_flows=True)
        else:
            m = flopy.mf6.ModflowGwe(sim, modelname=tname, save_flows=True)
        Dis = flopy.mf6.ModflowGwtdis if kind == "gwt" else flopy.mf6.ModflowGwedis
        Dis(m, nlay=S_NLAY, nrow=S_NROW, ncol=nc, delr=S_D, delc=S_D, top=S_TOP, botm=S_BOTM,
            xorigin=dis.xorigin.get_data(), yorigin=0.0)
        rows, cols, val = S_PLUME
        strt = np.zeros((S_NLAY, S_NROW, S_NCOL)) if kind == "gwt" else np.full((S_NLAY, S_NROW, S_NCOL), S_T0)
        strt[:, rows, cols] = val if kind == "gwt" else S_T0 + val / 4
        strt = strt[:, :, c0:c0 + nc]
        if kind == "gwt":
            flopy.mf6.ModflowGwtic(m, strt=strt)
            flopy.mf6.ModflowGwtadv(m, scheme="TVD")
            flopy.mf6.ModflowGwtdsp(m, alh=S_AL, ath1=S_AT, diffc=S_DIFFC)
            flopy.mf6.ModflowGwtmst(m, porosity=S_POR)
            flopy.mf6.ModflowGwtssm(m, sources=[("CHD-1", "AUX", "CONCENTRATION"), ("RCH-1", "AUX", "CONCENTRATION")])
            flopy.mf6.ModflowGwtoc(m, concentration_filerecord=f"{tname}.ucn", budget_filerecord=f"{tname}.cbc",
                                   saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
                                   printrecord=[("BUDGET", "ALL")])
        else:
            flopy.mf6.ModflowGweic(m, strt=strt)
            flopy.mf6.ModflowGweadv(m, scheme="TVD")
            flopy.mf6.ModflowGwecnd(m, alh=S_AL, ath1=S_AT, ktw=S_KTW, kts=S_KTS)
            flopy.mf6.ModflowGweest(m, porosity=S_POR, heat_capacity_solid=S_CPS, density_solid=S_RHOS)
            flopy.mf6.ModflowGwessm(m, sources=[("CHD-1", "AUX", "TEMPERATURE"), ("RCH-1", "AUX", "TEMPERATURE")])
            flopy.mf6.ModflowGweoc(m, temperature_filerecord=f"{tname}.ucn", budget_filerecord=f"{tname}.cbc",
                                   saverecord=[("TEMPERATURE", "ALL"), ("BUDGET", "ALL")],
                                   printrecord=[("BUDGET", "ALL")])
        Exg = flopy.mf6.ModflowGwfgwt if kind == "gwt" else flopy.mf6.ModflowGwfgwe
        Exg(sim, exgtype=f"GWF6-{kind.upper()}6", exgmnamea=gname, exgmnameb=tname, filename=f"{tname}.{kind}fx")
        tmods[gname] = tname
    names = list(tmods.values())
    # PITFALL (gwt-builder P10): the GWF IMS must be created before the transport IMS
    add_ims(sim, names, True, name=f"ims_{kind}")
    if split and not no_tr_exchange:
        rows = split_exchangedata()
        if kind == "gwt":
            flopy.mf6.ModflowGwtgwt(sim, exgtype="GWT6-GWT6", exgmnamea="gwt_w", exgmnameb="gwt_e",
                                    gwfmodelname1="gwf_w", gwfmodelname2="gwf_e", nexg=len(rows),
                                    exchangedata=rows, auxiliary=["ANGLDEGX", "CDIST"], boundnames=True,
                                    adv_scheme=adv_scheme, print_flows=True, save_flows=True,
                                    filename="split.gwtgwt", pname="split_t")
        else:
            flopy.mf6.ModflowGwegwe(sim, exgtype="GWE6-GWE6", exgmnamea="gwe_w", exgmnameb="gwe_e",
                                    gwfmodelname1="gwf_w", gwfmodelname2="gwf_e", nexg=len(rows),
                                    exchangedata=rows, auxiliary=["ANGLDEGX", "CDIST"], boundnames=True,
                                    adv_scheme=adv_scheme, print_flows=True, save_flows=True,
                                    filename="split.gwegwe", pname="split_e")


# ---- lgr: parent + child (flopy Lgr) ------------------------------------------------------------------
def make_lgr():
    """flopy.utils.lgrutil.Lgr. refine_mask: 0 = replaced by the child, 1 = stays a parent cell.
    PITFALL: the parent IDOMAIN must be refine_mask (0 under the child). With 1 everywhere the child
    area is counted twice (two parallel aquifers) and MF6 runs normally (P4)."""
    from flopy.utils.lgrutil import Lgr
    mask = np.ones((1, P_N, P_N), int)
    a, b = P_REF
    mask[:, a:b + 1, a:b + 1] = 0
    return Lgr(1, P_N, P_N, P_D, P_D, P_TOP, [P_BOT], refine_mask=mask, ncpp=NCPP, ncppl=[1])


def linear(x, y):
    return H0 + GRAD[0] * x + GRAD[1] * y


def build_lgr(ws, exe, *, exchange="plain", field="well", parent_idomain=None, edit_exg=None, no_xorigin=False,
              aux=True, solver=None):
    """exchange: plain | gnc (GNC on the exchange, ghost nodes in the parent = model 1) | xt3d (XT3D on
    the exchange; needs aux ANGLDEGX + CDIST). field: well (CHD H0 on the perimeter + pumping well) or
    linear (CHD = the exact linear field on the perimeter, no well)."""
    ws = Path(ws)
    lgr = make_lgr()
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    idp = lgr.refine_mask if parent_idomain is None else parent_idomain
    par = gwf_model(sim, "gwf_p", P_N, P_N, P_D, P_D, P_TOP, [P_BOT], K, K, idomain=idp)
    # PITFALL: child xorigin/yorigin = lgr.xll/lgr.yll (+ the parent's own origin) (P9); delr/delc/top/botm from Lgr
    chi = gwf_model(sim, "gwf_c", lgr.nrow, lgr.ncol, lgr.delr, lgr.delc, lgr.top, lgr.botm, K, K,
                    idomain=lgr.get_idomain(), xorigin=0.0 if no_xorigin else lgr.xll,
                    yorigin=0.0 if no_xorigin else lgr.yll)
    xp = (np.arange(P_N) + 0.5) * P_D
    yp = P_N * P_D - (np.arange(P_N) + 0.5) * P_D
    chd = []
    for i in range(P_N):
        for j in range(P_N):
            if i in (0, P_N - 1) or j in (0, P_N - 1):
                chd.append([(0, i, j), H0 if field == "well" else linear(xp[j], yp[i])])
    flopy.mf6.ModflowGwfchd(par, stress_period_data=chd, pname="CHD-1")
    if field == "well":
        ic = int((WELL_XY[1] - lgr.yll) // F_D)
        jc = int((WELL_XY[0] - lgr.xll) // F_D)
        flopy.mf6.ModflowGwfwel(chi, stress_period_data=[[(0, lgr.nrow - 1 - ic, jc), Q_WELL]], pname="WEL-1")
    # PITFALL: Lgr.get_exchange_data lists the PARENT cellid first: parent = exgmnamea (P1).
    # angldegx=True, cdist=True add the two aux columns that XT3D on the exchange (and specific
    # discharge) needs (P12). flopy 3.11 cdist is right only for an Lgr built at xllp = yllp = 0:
    # build Lgr at 0, 0 and shift the models with xorigin/yorigin instead (P7).
    rows = lgr.get_exchange_data(angldegx=aux, cdist=aux)
    if edit_exg:
        rows = edit_exg(rows)
    kw = dict(auxiliary=["ANGLDEGX", "CDIST"]) if aux else {}
    if exchange in ("xt3d", "gnc+xt3d"):
        kw["xt3d"] = True
    exg = flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="gwf_p", exgmnameb="gwf_c", nexg=len(rows),
                                  exchangedata=rows, print_flows=True, save_flows=True, filename="lgr.gwfgwf",
                                  pname="lgr", **kw)
    if exchange in ("gnc", "gnc+xt3d"):
        # PITFALL: flopy 3.11 ModflowGwfgwf(gncdata={...}) raises "TypeError: 'NoneType' object is not
        # callable" (P13): attach the GNC with exg.gnc.initialize(). Lgr.get_gnc_data() gives one GNC row
        # per exchange row (ghost nodes in model 1 = the coarse parent; zero rows where none is needed).
        exg.gnc.initialize(filename="lgr.gnc", **lgr.get_gnc_data())
    add_ims(sim, ["gwf_p", "gwf_c"], exchange != "plain" if solver is None else solver == "BICGSTAB",
             name="ims_gwf")
    return sim


def build_fine(ws, exe, field="well"):
    """Uniformly fine (F_D) single-model twin: CHD on the line of the parent CHD cell centres."""
    ws = Path(ws)
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    gwf = gwf_model(sim, "fine", F_N, F_N, F_D, F_D, P_TOP, [P_BOT], K, K, xorigin=F_X0, yorigin=F_X0)
    xc = F_X0 + (np.arange(F_N) + 0.5) * F_D
    yc = F_X0 + F_N * F_D - (np.arange(F_N) + 0.5) * F_D
    chd = [[(0, i, j), H0 if field == "well" else linear(xc[j], yc[i])]
           for i in range(F_N) for j in range(F_N) if i in (0, F_N - 1) or j in (0, F_N - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD-1")
    if field == "well":
        i = int((F_X0 + F_N * F_D - WELL_XY[1]) // F_D)
        j = int((WELL_XY[0] - F_X0) // F_D)
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, i, j), Q_WELL]], pname="WEL-1")
    add_ims(sim, ["fine"], False, name="ims_gwf")
    return sim


# ---- splitter: flopy Mf6Splitter cuts an existing single-model simulation ------------------------------
def build_splitter(ws, exe, *, fix=True):
    """Build the single GWF + GWT model in WS/ref, run it, and split it with flopy's Mf6Splitter into WS
    (gwf_0/gwf_1 + gwt_0/gwt_1). Returns (split simulation, splitter): splitter.reconstruct_array({0: a0,
    1: a1}) puts per-model arrays back on the original grid.
    PITFALL: split_model() on a GWF + GWT simulation silently DROPS the GWT models (only gwf_0/gwf_1 are
    written); use split_multi_model() (P17).
    PITFALL: split_multi_model() writes the GWT-GWT exchange without ADV_SCHEME (UPSTREAM next to TVD
    models: max |dC| 5.3 of 64, P6) and both exchanges without SAVE_FLOWS: fix=True sets them."""
    from flopy.mf6.utils import Mf6Splitter
    ws = Path(ws)
    run(build_split(ws / "ref", exe, split=False, transport="gwt"))
    src = flopy.mf6.MFSimulation.load(sim_ws=str(ws / "ref"), exe_name=exe, verbosity_level=0)
    labels = np.zeros((S_NROW, S_NCOL), int)
    labels[:, S_SPLIT:] = 1                       # model number of every (row, col)
    mfs = Mf6Splitter(src)
    new = mfs.split_multi_model(labels)
    new.set_sim_path(str(ws))
    if fix:
        for p in new._exchange_files.values():   # the simulation's exchange packages
            if isinstance(p, (flopy.mf6.ModflowGwfgwf, flopy.mf6.ModflowGwtgwt)):
                p.save_flows = True
            if isinstance(p, flopy.mf6.ModflowGwtgwt):
                p.adv_scheme = "TVD"              # = the models' ADV scheme
    return new, mfs


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="split", choices=["split", "lgr", "transport", "gwe", "splitter"])
    ap.add_argument("--exchange", default="plain", choices=["plain", "gnc", "xt3d"], help="lgr mode")
    ap.add_argument("--field", default="well", choices=["well", "linear"], help="lgr mode")
    ap.add_argument("--xt3d", action="store_true", help="split mode: XT3D on the GWF-GWF exchange")
    ap.add_argument("--ws", default="exchange_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    ws = Path(a.ws)
    ws.mkdir(parents=True, exist_ok=True)
    exe = os.path.abspath(a.exe) if os.path.exists(a.exe) else a.exe
    if a.mode == "split":
        sim = run(build_split(ws, exe, xt3d=a.xt3d))
        run(build_split(ws / "ref", exe, split=False))
    elif a.mode in ("transport", "gwe"):
        kind = "gwt" if a.mode == "transport" else "gwe"
        sim = run(build_split(ws, exe, transport=kind))
        run(build_split(ws / "ref", exe, split=False, transport=kind))
    elif a.mode == "splitter":
        sim, mfs = build_splitter(ws, exe)
        run(sim)
        c = {i: sim.get_model(f"gwt_{i}").output.concentration().get_data() for i in (0, 1)}
        print(f"splitter: reconstructed concentration shape {mfs.reconstruct_array(c).shape}")
    else:
        sim = run(build_lgr(ws, exe, exchange=a.exchange, field=a.field))
        run(build_fine(ws / "ref", exe, a.field))
    # PITFALL: every model has its own head file and grb; mf6_read.value_at on the parent next to the
    # child returns ~1e29 (inactive cells in its stencil). Use tools_exchange.value_at_sim(ws, x, y),
    # which interpolates over the active cells of all models (P8).
    for name in sim.model_names:
        m = sim.get_model(name)
        if m.model_type.startswith("gwf"):
            h = m.output.head().get_data()
            h = h[np.abs(h) < 1e29]
            print(f"mode={a.mode} model={name} cells={h.size} head min={h.min():.5f} max={h.max():.5f}")


if __name__ == "__main__":
    main()
