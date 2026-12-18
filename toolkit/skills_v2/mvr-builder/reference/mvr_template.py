"""Verified MVR (+ MVT / MVE) template (MF6 6.8.1, flopy 3.11.0). Copy and edit; do not import.

The water mover (MVR) takes water that a PROVIDER package would remove from the model (a WEL or
MAW pumping, a DRN discharging, UZF rejected infiltration / seepage, a LAK outlet, the outflow of
an SFR reach) and hands it to a RECEIVER (an SFR reach, a LAK lake, a MAW well, a UZF cell).
MVT (GWT) carries the solute and MVE (GWE) the heat of the moved water.

Units: meters and DAYS. MVR values: FACTOR is a FRACTION (0..1) of the provider rate; EXCESS,
THRESHOLD and UPTO values are RATES in m3/d (details.md P1).
Mover types (Qa = what the provider still has, Qp = its total, Qs = VALUE; details.md P2, P4):
  FACTOR     Q = min(VALUE * Qp, Qa)
  EXCESS     Q = Qa - Qs if Qa > Qs, else 0          (only the part above Qs)
  THRESHOLD  Q = Qs     if Qa >= Qs, else 0          (all or nothing)
  UPTO       Q = min(Qa, Qs)                         (a capped transfer)
IDs are 1-based in the MVR file and 0-based in flopy (flopy adds 1). Provider id = WEL/DRN ROW of
the current period's list (P5), MAW well, UZF cell, SFR reach, LAK OUTLET; receiver id = SFR reach,
LAK LAKE, MAW well, UZF cell.

Grid: 1 layer, 11 rows x 21 cols of 100 m, top 20 m, bottom 0 m, K 10 m/d, CHD west 12 m / east
10 m. Every mode has 2 stress periods (the second changes the mover so per-period balances differ).
Modes (see SKILL.md decision table):
  "well"  WEL (Q = -1000 m3/d) -> SFR reach 1, FACTOR 0.6 (p2 0.3); MAW (-500) -> SFR reach 10,
          FACTOR 1.0. Balance: moved = 600 / 300 and 500 m3/d exactly; GWF 'WEL' = -(1000 - moved).
  "uzf"   UZF (Newton, transient): 10 cells with finf 0.02 > vks 0.01 m/d -> rejected infiltration
          (finf - vks) * A = 100 m3/d per cell -> SFR (FACTOR 1); WEL irrigation (-200) -> 2 UZF
          cells with finf 0 (FACTOR 0.4 each = 80 m3/d); SFR reach 19 -> irrigated cell 1, UPTO 15
          (80 + 15 < vks * A = 100 m3/d, so none is rejected).
  "drn"   2 DRN cells -> SFR: DRN 1 EXCESS 50 (moves Qa - 50), DRN 2 THRESHOLD 50 (moves 50);
          p2: values 1e4 -> both move 0.
  "lak"   tributary SFR (4 reaches) -> LAK (FACTOR 1); LAK weir outlet -> main-stem SFR reach,
          UPTO 800 (p2 UPTO 1e5 = all of it).
  "mvt"   "lak" + GWT + a WEL (-300, FACTOR 1) -> SFR: tributary INFLOW C = 10, lake starts at 0,
          aquifer at 1; LKT + SFT + MVT. Mass moved = Q_moved x C_provider (tributary reach, lake,
          aquifer cell of the WEL).
  "mve"   "lak" + GWE: tributary INFLOW T = 20 C, lake/aquifer 10 C; LKE + SFE + MVE.

Run:   python mvr_template.py --mode well --ws /path/to/ws --exe /path/to/mf6
Check: python skills_v2/tools/check_all.py WS   (or scripts/check_mvr.py WS)
"""

from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

# ---------------------------------------------------------------- inputs (m, d)
NLAY, NROW, NCOL = 1, 11, 21
DELR = DELC = 100.0
TOP, BOT = 20.0, 0.0
K = 10.0
H_W, H_E = 12.0, 10.0
PER = [(10.0, 5, 1.0), (10.0, 5, 1.0)]      # two periods of 10 d, 5 steps each

# stream (SFR): main stem along row 5
STREAM_ROW = 5
RWID, RGRD, RBTH, RHK, MANNING = 10.0, 1.0e-3, 1.0, 1.0, 0.035
RTP = 10.5                     # m channel bottom (sfr-builder P2)
Q_STREAM = 5000.0              # m3/d INFLOW at the headwater reach of the main stem

# well mode
Q_WEL, F_WEL = -1000.0, (0.6, 0.3)      # WEL rate, FACTOR in p1 / p2
Q_MAW = -500.0

# uzf mode
FINF, VKS = 0.02, 0.01                  # m/d; finf > vks -> rejected infiltration
THTR, THTS, EPS, SURFDEP = 0.05, 0.35, 3.5, 0.5
UZF_REJ_CELLS = [(i, j) for i in (8, 9) for j in range(8, 13)]     # 10 cells, finf > vks
UZF_IRR_CELLS = [(8, 15), (9, 15)]                                  # irrigated, finf 0
Q_IRR, F_IRR = -200.0, 0.4             # 80 m3/d per irrigated cell (< VKS * A = 100)
UPTO_DIV = 15.0                         # m3/d diverted from the last stream reach to irrigated cell 1

# drn mode
DRN_CELLS = [(8, 3), (8, 6)]
DRN_ELEV, DRN_COND = 10.0, 100.0
QS_DRN = (50.0, 1.0e4)                  # EXCESS / THRESHOLD value, p1 / p2

# lak mode
LAKE_CELLS = [(i, j) for i in (1, 2) for j in (2, 3, 4)]
LAKE_BOT = 11.0                         # top of the lake cells is lowered to this (lake on top)
BEDLEAK = 0.01                          # 1/d
WEIR_INV, WEIR_W = 11.5, 10.0
TRIB_CELLS = [(0, j) for j in (1, 2, 3, 4)]
Q_TRIB = 3000.0
UPTO_LAK = (800.0, 1.0e5)
MAIN_START = 5                          # lak modes: main stem starts at column 5
WEL_MVT_CELL, Q_WEL_MVT = (8, 12), -300.0   # mvt mode: pumped groundwater -> main stem

# transport / energy
C_TRIB, POROSITY = 10.0, 0.25
C_AQ0 = 1.0                             # mvt: initial aquifer concentration
T_AMB, T_TRIB = 10.0, 20.0
RHO_W, C_W, RHO_S, C_S = 1000.0, 4184.0, 2650.0, 880.0
KTW, KTS = 0.58 * 86400, 2.5 * 86400

SIM, GWF, GWT, GWE = "sim", "gwf", "gwt", "gwe"


def mvr_package(gwf, packages, perioddata, **kw):
    """perioddata: {kper: [(pname1, id1, pname2, id2, mvrtype, value), ...]} with 0-BASED ids.

    PITFALL (P13): flopy adds 1 to id1/id2; an id beyond the package size stops MF6.
    PITFALL (P1): FACTOR is a FRACTION, EXCESS/THRESHOLD/UPTO values are RATES (m3/d). FACTOR 600
    (a rate) silently moves ALL of the water; UPTO 0.6 (a fraction) moves 0.6 m3/d.

    PITFALL (P3): MVR period data PERSISTS: a period not given reuses the previous period's
    movers ("REUSING MVRS FROM LAST STRESS PERIOD"). To stop moving, give that period an EMPTY
    list ({1: []}), which flopy writes as an empty PERIOD block.
    PITFALL (P12): pname1/pname2 must be the pnames written in the GWF name file. Give every
    provider/receiver an explicit pname: flopy's default is "wel_0", not MF6's "WEL-1".
    """
    maxmvr = max((len(v) for v in perioddata.values()), default=1) or 1
    return flopy.mf6.ModflowGwfmvr(
        gwf, pname="MVR-1", maxmvr=maxmvr, maxpackages=len(packages), packages=[[p] for p in packages],
        perioddata=perioddata,
        # print_flows: the per-mover table (AVAILABLE and PROVIDED rate) in the .lst; check_mvr
        # uses it to test the FACTOR/EXCESS/THRESHOLD/UPTO rule. budget file: MOVER-FLOW records.
        print_input=True, print_flows=True,
        budget_filerecord=f"{GWF}.mvr.bud", budgetcsv_filerecord=f"{GWF}.mvr.bud.csv", **kw)


def sfr_package(gwf, cells, pname="SFR-1", inflow=Q_STREAM, rtp=RTP, chains=None, **kw):
    """Straight chains of reaches; chains = list of lists of reach numbers (upstream first)."""
    n = len(cells)
    chains = chains or [list(range(n))]
    conn = {r: [] for r in range(n)}
    for ch in chains:
        for a, b in zip(ch[:-1], ch[1:]):
            conn[a].append(-b)          # sfr-builder P11: + upstream, - downstream
            conn[b].append(a)
    pkd = [[r, (0, *cells[r]), DELR, RWID, RGRD, rtp if np.isscalar(rtp) else rtp[r], RBTH, RHK, MANNING,
            len(conn[r]), 1.0, 0] for r in range(n)]
    per = {0: [[ch[0], "INFLOW", inflow if np.isscalar(inflow) else inflow[k]] for k, ch in enumerate(chains)
               if (inflow if np.isscalar(inflow) else inflow[k]) > 0]}
    return flopy.mf6.ModflowGwfsfr(
        gwf, pname=pname, nreaches=n, packagedata=pkd, connectiondata=[[r] + conn[r] for r in range(n)],
        perioddata=per, time_conversion=86400.0,
        # PITFALL (P11): 'mover' is needed on EVERY provider AND receiver package (MF6 stops if not).
        mover=True, save_flows=True, print_flows=True,
        stage_filerecord=f"{GWF}.sfr.stg", budget_filerecord=f"{GWF}.sfr.bud", **kw)


def build(ws: Path, exe: str, mode: str) -> flopy.mf6.MFSimulation:
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(PER), perioddata=PER)
    uzf = mode == "uzf"
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True, newtonoptions="NEWTON" if uzf else None)
    # PITFALL (P15): MVR needs >= 2 outer iterations per step ("MOVER PACKAGE REQUIRES AT LEAST TWO
    # OUTER ITERATIONS"); LAK needs many (lak-builder P16): outer_maximum 500.
    ims = flopy.mf6.ModflowIms(sim, filename=f"{GWF}.ims", complexity="MODERATE", outer_maximum=500,
                               outer_dvclose=1e-6, inner_dvclose=1e-8, linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims, [GWF])
    top = np.full((NROW, NCOL), TOP)
    lakes = mode in ("lak", "mvt", "mve")
    if lakes:
        for i, j in LAKE_CELLS:
            top[i, j] = LAKE_BOT
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC, top=top, botm=BOT)
    flopy.mf6.ModflowGwfic(gwf, strt=11.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1 if uzf else 0, k=K, save_specific_discharge=True,
                            save_saturation=True)
    if uzf:
        flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=THTS - THTR, transient={0: True})
    aux = {"mvt": "CONCENTRATION", "mve": "TEMPERATURE"}.get(mode)
    chd = [[(0, i, j), H_W if j == 0 else H_E] + ([T_AMB if mode == "mve" else 0.0] if aux else [])
           for i in range(NROW) for j in (0, NCOL - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD-1", auxiliary=[aux] if aux else None)

    cells = [(STREAM_ROW, j) for j in range(1, NCOL - 1)]           # main stem, 19 reaches
    if mode == "well":
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [[(0, 2, 10), Q_WEL]]}, pname="WEL-1",
                                mover=True, save_flows=True)
        flopy.mf6.ModflowGwfmaw(gwf, pname="MAW-1", nmawwells=1, mover=True, save_flows=True,
                                packagedata=[(0, 0.15, BOT, 11.0, "THIEM", 1)],
                                connectiondata=[(0, 0, (0, 8, 10), TOP, BOT, 0.0, 0.0)],
                                perioddata={0: [(0, "rate", Q_MAW)]}, budget_filerecord=f"{GWF}.maw.bud",
                                head_filerecord=f"{GWF}.maw.hds")
        sfr_package(gwf, cells)
        # PITFALL (P6): a WEL provider only moves what it actually pumps (an injection well provides
        # 0; auto_flow_reduce cuts it). PITFALL (P7): the moved part is booked in the GWF budget as
        # WEL-TO-MVR (-600) and 'WEL' holds only the remainder (-400, not -1000); MAW: RATE-TO-MVR.
        # PITFALL (P5): the WEL provider id is the ROW of the current period's WEL list: keep the
        # row order when a later period redefines the list, or restate the movers.
        mvr_package(gwf, ["WEL-1", "MAW-1", "SFR-1"],
                    {0: [("WEL-1", 0, "SFR-1", 0, "FACTOR", F_WEL[0]), ("MAW-1", 0, "SFR-1", 9, "FACTOR", 1.0)],
                     1: [("WEL-1", 0, "SFR-1", 0, "FACTOR", F_WEL[1]), ("MAW-1", 0, "SFR-1", 9, "FACTOR", 1.0)]})

    elif mode == "uzf":
        sfr_package(gwf, cells)
        uzcells = UZF_REJ_CELLS + UZF_IRR_CELLS
        pd = [[n, (0, i, j), 1, -1, SURFDEP, VKS, THTR, THTS, THTR, EPS] for n, (i, j) in enumerate(uzcells)]
        spd = [[n, FINF if (i, j) in UZF_REJ_CELLS else 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
               for n, (i, j) in enumerate(uzcells)]
        flopy.mf6.ModflowGwfuzf(gwf, pname="UZF-1", nuzfcells=len(pd), ntrailwaves=7, nwavesets=40,
                                packagedata=pd, perioddata={0: spd}, mover=True, save_flows=True,
                                budget_filerecord=f"{GWF}.uzf.bud")
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [[(0, 2, 15), Q_IRR]]}, pname="WEL-1",
                                mover=True, save_flows=True)
        # PITFALL (P10): UZF provider id = UZF cell; it provides only rejected infiltration (+ seepage
        # with simulate_gwseep), (finf - vks) * A. Each rejecting cell -> the reach of its column.
        moves = [("UZF-1", n, "SFR-1", j - 1, "FACTOR", 1.0) for n, (i, j) in enumerate(UZF_REJ_CELLS)]
        n0 = len(UZF_REJ_CELLS)
        # PITFALL (P4): several movers from ONE provider run in input order; FACTOR takes a fraction
        # of the provider TOTAL (capped at what is left), EXCESS/THRESHOLD/UPTO see what is LEFT.
        # Two FACTOR 0.4 movers move 80 + 80 of 200. PITFALL (P10): water delivered to a UZF cell is
        # infiltration: above vks * A (100 m3/d here) it is rejected and leaves the model.
        moves += [("WEL-1", 0, "UZF-1", n0 + k, "FACTOR", F_IRR) for k in range(len(UZF_IRR_CELLS))]
        # Stream diversion onto a field: the last reach's outflow, UPTO 15 m3/d, to irrigated cell 1
        # (80 + 15 = 95 m3/d < vks * A: nothing rejected). The rest of the reach outflow leaves.
        moves.append(("SFR-1", len(cells) - 1, "UZF-1", n0, "UPTO", UPTO_DIV))
        mvr_package(gwf, ["UZF-1", "WEL-1", "SFR-1"], {0: moves})

    elif mode == "drn":
        flopy.mf6.ModflowGwfdrn(gwf, stress_period_data={0: [[(0, i, j), DRN_ELEV, DRN_COND] for i, j in DRN_CELLS]},
                                pname="DRN-1", mover=True, save_flows=True)
        sfr_package(gwf, cells)
        mvr_package(gwf, ["DRN-1", "SFR-1"],
                    {k: [("DRN-1", 0, "SFR-1", 2, "EXCESS", QS_DRN[k]),
                         ("DRN-1", 1, "SFR-1", 5, "THRESHOLD", QS_DRN[k])] for k in (0, 1)})

    else:   # lak, mvt, mve
        trib = TRIB_CELLS
        main = [(STREAM_ROW, j) for j in range(MAIN_START, NCOL - 1)]
        nt = len(trib)
        sfr_package(gwf, trib + main, rtp=[12.5] * nt + [RTP] * len(main),
                    chains=[list(range(nt)), list(range(nt, nt + len(main)))], inflow=[Q_TRIB, 0.0])
        conn = [[0, k, (0, i, j), "VERTICAL", BEDLEAK, 0.0, 0.0, 0.0, 0.0] for k, (i, j) in enumerate(LAKE_CELLS)]
        # lakeout -1 = external (lak-builder P11); outlet flow is what the mover can take.
        flopy.mf6.ModflowGwflak(gwf, pname="LAK-1", nlakes=1, noutlets=1, time_conversion=86400.0,
                                packagedata=[[0, WEIR_INV + 0.1, len(conn)]], connectiondata=conn,
                                outlets=[[0, 0, -1, "WEIR", WEIR_INV, WEIR_W, 0.0, 0.0]],
                                perioddata={0: [[0, "status", "ACTIVE"]]}, mover=True, save_flows=True,
                                print_flows=True, stage_filerecord=f"{GWF}.lak.stg",
                                budget_filerecord=f"{GWF}.lak.bud")
        # SFR provider id = reach (its outflow); LAK provider id = OUTLET; LAK receiver id = LAKE.
        # PITFALL (P2): UPTO 800 of a 2670 m3/d outlet: the other 1870 m3/d stays on the outlet's
        # own route (here lakeout -1: EXT-OUTFLOW, it leaves the model).
        pkgs = ["SFR-1", "LAK-1"]
        moves = {k: [("SFR-1", nt - 1, "LAK-1", 0, "FACTOR", 1.0),
                     ("LAK-1", 0, "SFR-1", nt, "UPTO", UPTO_LAK[k])] for k in (0, 1)}
        if mode == "mvt":
            # PITFALL (P9): a WEL (no advanced transport package) hands on the CELL concentration.
            i, j = WEL_MVT_CELL
            flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [[(0, i, j), Q_WEL_MVT]]}, pname="WEL-1",
                                    mover=True, save_flows=True)
            pkgs.append("WEL-1")
            for k in (0, 1):
                moves[k].append(("WEL-1", 0, "SFR-1", nt + j - MAIN_START, "FACTOR", 1.0))
        mvr_package(gwf, pkgs, moves)

    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])

    if mode in ("mvt", "mve"):
        _transport(sim, mode, top)
    return sim


def _transport(sim, mode, top):
    heat = mode == "mve"
    name = GWE if heat else GWT
    m = (flopy.mf6.ModflowGwe if heat else flopy.mf6.ModflowGwt)(sim, modelname=name, save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename=f"{name}.ims", complexity="SIMPLE", linear_acceleration="BICGSTAB",
                               outer_dvclose=1e-8, inner_dvclose=1e-10)
    sim.register_ims_package(ims, [name])
    P = flopy.mf6
    (P.ModflowGwedis if heat else P.ModflowGwtdis)(m, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC,
                                                   top=top, botm=BOT)
    c0 = T_AMB if heat else 0.0
    (P.ModflowGweic if heat else P.ModflowGwtic)(m, strt=T_AMB if heat else C_AQ0)
    (P.ModflowGweadv if heat else P.ModflowGwtadv)(m, scheme="TVD")
    if heat:
        # XT3D stays on (the MF6 default; v2.7): xt3d_off drops the cross-dispersion terms of flow oblique to
        # the grid, and copies of this line into 2-D / 3-D models were wrong (step 2b HTR01 +13 %, HTR02 +18 %,
        # MTR05 -6 %). Turn it off only for 1-D flow along a grid axis (gwe P11).
        P.ModflowGwecnd(m, alh=10.0, ath1=1.0, ktw=KTW, kts=KTS)
        P.ModflowGweest(m, porosity=POROSITY, density_water=RHO_W, heat_capacity_water=C_W,
                        density_solid=RHO_S, heat_capacity_solid=C_S)
    else:
        P.ModflowGwtmst(m, porosity=POROSITY)
        # XT3D stays on (the MF6 default; v2.7): xt3d_off drops the cross-dispersion terms of flow oblique to
        # the grid, and copies of this line into 2-D / 3-D models were wrong (step 2b HTR01 +13 %, HTR02 +18 %,
        # MTR05 -6 %). Turn it off only for 1-D flow along a grid axis (gwe P11).
        P.ModflowGwtdsp(m, alh=10.0, ath1=1.0, diffc=0.0)
    aux = "TEMPERATURE" if heat else "CONCENTRATION"
    (P.ModflowGwessm if heat else P.ModflowGwtssm)(m, sources=[("CHD-1", "AUX", aux)])
    nt = len(TRIB_CELLS)
    nreach = nt + NCOL - 1 - MAIN_START
    cin = T_TRIB if heat else C_TRIB
    # PITFALL (P9): the moved water carries the PROVIDER's concentration/temperature only if every
    # advanced provider AND receiver has its transport package (SFT/LKT/MWT/UZT or SFE/LKE/MWE/UZE).
    # Without LKT the lake silently swallows the solute sent to it (MVT moves 0) and its outlet
    # carries the aquifer-cell C. PITFALL (P14): MVT/MVE itself is required (MF6 stops without it).
    kw = dict(save_flows=True, print_flows=True)
    if heat:
        P.ModflowGwesfe(m, pname="SFE-1", flow_package_name="SFR-1", packagedata=[[r, c0, 0.0, RWID]
                        for r in range(nreach)], reachperioddata={0: [[0, "INFLOW", cin]]},
                        temperature_filerecord=f"{name}.sfe.bin", budget_filerecord=f"{name}.sfe.bud", **kw)
        P.ModflowGwelke(m, pname="LKE-1", flow_package_name="LAK-1", packagedata=[[0, c0, 0.0, 1.0]],
                        temperature_filerecord=f"{name}.lke.bin", budget_filerecord=f"{name}.lke.bud", **kw)
        P.ModflowGwemve(m, pname="MVE-1", print_flows=True, save_flows=True, budget_filerecord=f"{name}.mve.bud")
    else:
        P.ModflowGwtsft(m, pname="SFT-1", flow_package_name="SFR-1", packagedata=[[r, c0] for r in range(nreach)],
                        reachperioddata={0: [[0, "INFLOW", cin]]},
                        concentration_filerecord=f"{name}.sft.bin", budget_filerecord=f"{name}.sft.bud", **kw)
        P.ModflowGwtlkt(m, pname="LKT-1", flow_package_name="LAK-1", packagedata=[[0, c0]],
                        concentration_filerecord=f"{name}.lkt.bin", budget_filerecord=f"{name}.lkt.bud", **kw)
        # MVT-FLOW in the budget file is POSITIVE (mass leaving the provider); MOVER-FLOW is negative (P7).
        P.ModflowGwtmvt(m, pname="MVT-1", print_flows=True, save_flows=True, budget_filerecord=f"{name}.mvt.bud")
    oc = P.ModflowGweoc if heat else P.ModflowGwtoc
    key = "TEMPERATURE" if heat else "CONCENTRATION"
    oc(m, **{f"{key.lower()}_filerecord": f"{name}.ucn"}, budget_filerecord=f"{name}.cbc",
       saverecord=[(key, "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    P.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea=GWF, exgmnameb=name) if heat else \
        P.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=name)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="well", choices=["well", "uzf", "drn", "lak", "mvt", "mve"])
    ap.add_argument("--ws", default="mvr_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    sim = build(Path(a.ws), a.exe, a.mode)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    cbc = flopy.utils.CellBudgetFile(str(Path(a.ws) / f"{GWF}.mvr.bud"), precision="double")
    last = cbc.recordarray["totim"].max()
    print(f"mode={a.mode}  moved at t = {last:g} d:")
    for i, r in enumerate(cbc.recordarray):
        d = cbc.get_record(i)
        if r["totim"] == last and len(d):
            for n1, n2, q in d:
                # PITFALL (P8): MOVER-FLOW q is NEGATIVE (water leaving the provider).
                print(f"  {r['paknam'].decode().strip()} {n1} -> {r['paknam2'].decode().strip()} {n2}: {-q:.4f} m3/d")


if __name__ == "__main__":
    main()
