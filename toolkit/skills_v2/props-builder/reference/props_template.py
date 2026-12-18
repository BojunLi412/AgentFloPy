"""Verified props-builder template (MF6 6.8.1, flopy 3.11.0): time-varying K (TVK) and storage (TVS),
array recharge/ET (RCHA, EVTA), grid-based boundaries (CHDG, WELG, RIVG, GHBG, DRNG) and OBS.
Copy and edit; do not import (except scripts/selftest.py).

Units: meters and DAYS (K in m/d, Q in m3/d, recharge and ET rates in m/d, Ss in 1/m).
Every mode also builds its TWIN(S) in WS/twin_*/ (an independent formulation of the same model) and
prints the comparison, so the main model is checked against them:

  "tvk"     3 steady periods; TVK lowers k, k22 AND k33 in a clogged zone at the start of period 2;
            period 3 has an empty TVK block (the change persists). Twins: twin_base (original K),
            twin_zone (zone K from the start). Heads: period 1 = twin_base, periods 2 and 3 = twin_zone.
  "tvs"     transient well, 2 periods; TVS lowers ss 1e-3 -> 2e-4 (compaction) at period 2, with an STO
            PERIOD block for period 2 and DISABLE_STORAGE_CHANGE_INTEGRATION. Twin: twin_restart (period 2
            alone, STO ss = 2e-4, strt = heads at the end of period 1).
  "arrays"  RCHA (zones, irch to layer 2 under inactive top cells) + EVTA (surface, rate, depth).
            Twin: twin_list (list RCH + list EVT, same cells and values). Budgets identical.
  "grid"    CHDG, WELG, RIVG, GHBG, DRNG (3.0e30 = no boundary), 2 periods (river stage drops).
            Twin: twin_list (CHD, WEL, RIV, GHB, DRN lists). Heads and budgets identical.
  "obs"     steady period then pumping; OBS head, drawdown, flow-ja-face (model OBS) and chd, wel, riv
            package OBS; compare with the head and budget files (scripts/selftest.py, check_props.py).

Run:  python props_template.py --mode tvk --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

SIM, GWF = "sim", "gwf"
DNODATA = 3.0e30          # PITFALL: the ONLY "no boundary" value of CHDG/WELG/RIVG/GHBG/DRNG (P11)

# ---------------------------------------------------------------- tvk mode (m, d)
TVK_NL, TVK_NR, TVK_NC, TVK_D = 2, 15, 21, 10.0
K0, K33_0 = 10.0, 1.0                     # m/d; k22 = k (given explicitly)
KZ, K33Z = 0.5, 0.05                      # clogged zone, from the start of period 2
TVK_ZONE = [(0, r, c) for r in range(4, 10) for c in range(8, 14)]
TVK_RCH = 5e-3
# ---------------------------------------------------------------- tvs mode
TVS_N, TVS_D = 21, 50.0
SS1, SS2, SY = 1e-3, 2e-4, 0.2            # ss before / after compaction (1/m)
Q_TVS = -500.0
TVS_PER = (5.0, 10, 1.0)
# ---------------------------------------------------------------- arrays mode
AR_NL, AR_NR, AR_NC, AR_D = 2, 10, 15, 100.0
AR_INACTIVE_COLS = 3                      # layer 1 absent (idomain 0) in columns 0..2
RCH_W, RCH_E = 1e-3, 4e-4                 # m/d, west (cols < 7) / east zone
EVT_SURF, EVT_RATE, EVT_DEPTH = 16.0, 5e-4, 3.0   # ELEVATION (m), max rate (m/d), extinction depth (m)
AR_HCHD = 15.0
# ---------------------------------------------------------------- grid mode
GR_NL, GR_NR, GR_NC, GR_D = 2, 12, 20, 50.0
GR_CHD_W, GR_CHD_E = 16.0, 12.0
GR_RIV_STAGE = (14.0, 13.5)               # period 1, period 2
GR_RIV_COND, GR_RIV_RBOT = 200.0, 12.5
GR_WELLS = [((1, 3, 5), -300.0), ((1, 8, 15), -200.0)]
GR_GHB = (15.0, 10.0)                     # bhead, cond on row 0
GR_DRN = (14.5, 50.0)                     # elev, cond on the last row
# ---------------------------------------------------------------- obs mode
OB_N, OB_D = 21, 20.0
OB_WELL, OB_Q = (0, 10, 10), -300.0
OB_RIV = ((0, 3, 15), 19.6, 50.0, 18.0)   # cell, stage, cond, rbot


def _sim(ws, per):
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=str(EXE))
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(per), perioddata=per)
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, inner_dvclose=1e-10,
                         outer_maximum=200, inner_maximum=300)
    return sim, flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)


def _oc(gwf):
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])


# ================================================================ tvk
def build_tvk(ws, variant="main", plant=None):
    nper = 3 if variant == "main" else 1
    sim, gwf = _sim(ws, [(1.0, 1, 1.0)] * nper)
    flopy.mf6.ModflowGwfdis(gwf, nlay=TVK_NL, nrow=TVK_NR, ncol=TVK_NC, delr=TVK_D, delc=TVK_D, top=20.0,
                            botm=[10.0, 0.0])
    flopy.mf6.ModflowGwfic(gwf, strt=12.0)
    shp = (TVK_NL, TVK_NR, TVK_NC)
    k, k22, k33 = np.full(shp, K0), np.full(shp, K0), np.full(shp, K33_0)
    if variant == "twin_zone":
        for c in TVK_ZONE:
            k[c], k22[c], k33[c] = KZ, KZ, K33Z
    npf = flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k22=k22, k33=k33, save_flows=True)
    if variant == "main":
        # PITFALL: TVK "k" changes K only; k22 (given here) and k33 keep their START values, k33 also when
        # defaulted from k or given as a ratio (K33OVERK); an OMITTED k22 follows k. List all three for an
        # isotropic change (P2).
        rows = [[c, key, v] for c in TVK_ZONE for key, v in (("k", KZ), ("k22", KZ), ("k33", K33Z))]
        if plant == "k_only":
            rows = [[c, "k", KZ] for c in TVK_ZONE]
        # PITFALL: a TVK value PERSISTS in later periods, also through an empty block (P1): to restore
        # the original K, list the original values again in that period.
        flopy.mf6.ModflowUtltvk(npf, print_input=True, perioddata={1: rows, 2: []})
    chd = [[(l, r, 0), 15.0] for l in range(TVK_NL) for r in range(TVK_NR)]
    chd += [[(l, TVK_NR - 1, c), 10.0] for l in range(TVK_NL) for c in range(1, TVK_NC)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD-1", save_flows=True)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=TVK_RCH, pname="RCH-1", save_flows=True)
    if variant == "main":
        # PITFALL: OBS cellids are 0-based in flopy and written 1-based (P15); "head" = the cell head (P16).
        flopy.mf6.ModflowUtlobs(gwf, filename=f"{GWF}.obs", continuous={
            f"{GWF}.obs.csv": [("h_zone", "head", (0, 6, 10)), ("h_up", "head", (0, 6, 3))]})
    _oc(gwf)
    return sim


# ================================================================ tvs
def build_tvs(ws, variant="main", plant=None, strt=None):
    per = [TVS_PER, TVS_PER] if variant == "main" else [TVS_PER]
    sim, gwf = _sim(ws, per)
    n = TVS_N
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=TVS_D, delc=TVS_D, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=20.0 if strt is None else strt)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, save_flows=True)
    if variant == "main":
        # PITFALL: TVS is applied ONLY in periods that have their own STO PERIOD block (MF6 6.8.1, P3):
        # write transient={0: True, 1: True}, not just {0: True}.
        tr = {0: True} if plant == "no_sto_block" else {0: True, 1: True}
        sto = flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=SS1, sy=SY, transient=tr, save_flows=True)
        # PITFALL: without DISABLE_STORAGE_CHANGE_INTEGRATION MF6 conserves Ss*V*h measured from elevation
        # 0: lowering ss 5x made the head jump 17.19 -> 82.89 m (P4). Keep the option for "ss changes".
        flopy.mf6.ModflowUtltvs(sto, print_input=True,
                                disable_storage_change_integration=None if plant == "integration" else True,
                                perioddata={1: [[(0, i, j), "ss", SS2] for i in range(n) for j in range(n)]})
    else:
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=SS2, sy=SY, transient={0: True}, save_flows=True)
    edge = [(0, i, j) for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[c, 20.0] for c in edge], pname="CHD-1", save_flows=True)
    # PITFALL: pumping is NEGATIVE.
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, n // 2, n // 2), Q_TVS]], pname="WEL-1", save_flows=True)
    _oc(gwf)
    return sim


# ================================================================ arrays
def _ar_rch():
    return np.where(np.arange(AR_NC)[None, :] < 7, RCH_W, RCH_E) * np.ones((AR_NR, 1))


def _ar_layer():
    """0-based layer that receives recharge / ET in each column (highest active)."""
    lay = np.zeros((AR_NR, AR_NC), int)
    lay[:, :AR_INACTIVE_COLS] = 1
    return lay


def build_arrays(ws, variant="main", plant=None):
    sim, gwf = _sim(ws, [(1.0, 1, 1.0)])
    idom = np.ones((AR_NL, AR_NR, AR_NC), int)
    idom[0, :, :AR_INACTIVE_COLS] = 0
    flopy.mf6.ModflowGwfdis(gwf, nlay=AR_NL, nrow=AR_NR, ncol=AR_NC, delr=AR_D, delc=AR_D, top=20.0,
                            botm=[10.0, 0.0], idomain=idom)
    flopy.mf6.ModflowGwfic(gwf, strt=AR_HCHD)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=5.0, k33=0.5, save_flows=True)
    chd = [[(l, r, AR_NC - 1), AR_HCHD] for l in range(AR_NL) for r in range(AR_NR)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD-1", save_flows=True)
    rch, lay = _ar_rch(), _ar_layer()
    depth = -EVT_DEPTH if plant == "evt_negdepth" else EVT_DEPTH
    if variant == "main":
        # PITFALL: RCHA on inactive top cells is DROPPED (not moved down), FIXED_CELL or not (P6):
        # point irch at the highest active layer. flopy irch/ievt are 0-BASED (written +1, P8).
        kw = {} if plant == "no_irch" else {"irch": lay}
        # PITFALL: pass every array; flopy's silent defaults are recharge 0.001 and surface 0, rate 0.001,
        # depth 1 (P9).
        flopy.mf6.ModflowGwfrcha(gwf, recharge=rch, pname="RCH-1", save_flows=True, **kw)
        # PITFALL: surface is an ELEVATION, depth a positive extinction DEPTH; EVTA is linear only (P10).
        flopy.mf6.ModflowGwfevta(gwf, surface=EVT_SURF, rate=EVT_RATE, depth=depth, ievt=lay, pname="EVT-1",
                                 save_flows=True)
    else:
        cells = [((int(lay[r, c]), r, c), r, c) for r in range(AR_NR) for c in range(AR_NC)]
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[cid, rch[r, c]] for cid, r, c in cells], pname="RCH-1",
                                save_flows=True)
        flopy.mf6.ModflowGwfevt(gwf, stress_period_data=[[cid, EVT_SURF, EVT_RATE, depth] for cid, r, c in cells],
                                pname="EVT-1", save_flows=True)
    _oc(gwf)
    return sim


# ================================================================ grid
def _gr_cells():
    nl, nr, nc = GR_NL, GR_NR, GR_NC
    chd = [((l, r, 0), GR_CHD_W) for l in range(nl) for r in range(nr)] + \
          [((l, r, nc - 1), GR_CHD_E) for l in range(nl) for r in range(nr)]
    riv = [(0, r, 10) for r in range(nr)]
    ghb = [(0, 0, c) for c in range(1, nc - 1)]
    drn = [(0, nr - 1, c) for c in range(1, nc - 1)]
    return chd, riv, ghb, drn


def build_grid(ws, variant="main", plant=None):
    sim, gwf = _sim(ws, [(1.0, 1, 1.0), (1.0, 1, 1.0)])
    shp = (GR_NL, GR_NR, GR_NC)
    flopy.mf6.ModflowGwfdis(gwf, nlay=GR_NL, nrow=GR_NR, ncol=GR_NC, delr=GR_D, delc=GR_D, top=20.0,
                            botm=[10.0, 0.0])
    flopy.mf6.ModflowGwfic(gwf, strt=15.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=5.0, k33=0.5, save_flows=True)
    chd, riv, ghb, drn = _gr_cells()
    if variant == "main":
        def arr(cells_vals, fill=DNODATA):
            a = np.full(shp, fill)
            for c, v in cells_vals:
                a[c] = v
            return a
        # PITFALL: only 3.0e30 means "no boundary"; 0 / -999 / 1e30 / NaN make every cell a boundary (P11).
        flopy.mf6.ModflowGwfchdg(gwf, head=arr(chd, 0.0 if plant == "chd_fill0" else DNODATA), pname="CHD-1",
                                 save_flows=True)
        rivd = {}
        for k, stg in enumerate(GR_RIV_STAGE):
            st = arr([(c, stg) for c in riv])
            if plant == "riv_no_stage" and k == 0:
                st[riv[0]] = DNODATA          # PITFALL: stage decides; this cell is DROPPED although cond/rbot are set (P12)
            rivd[k] = {"stage": st, "cond": arr([(c, GR_RIV_COND) for c in riv]),
                       "rbot": arr([(c, GR_RIV_RBOT) for c in riv])}
        # PITFALL: set stage, cond AND rbot at every river cell (the first array, stage, decides; a 3.0e30
        # left in cond is used as a conductance: head pinned, discrepancy 200 %, P12).
        flopy.mf6.ModflowGwfrivg(gwf, stage={k: v["stage"] for k, v in rivd.items()},
                                 cond={k: v["cond"] for k, v in rivd.items()},
                                 rbot={k: v["rbot"] for k, v in rivd.items()}, pname="RIV-1", save_flows=True)
        flopy.mf6.ModflowGwfwelg(gwf, q=arr(GR_WELLS), pname="WEL-1", save_flows=True)
        flopy.mf6.ModflowGwfghbg(gwf, bhead=arr([(c, GR_GHB[0]) for c in ghb]), cond=arr([(c, GR_GHB[1]) for c in ghb]),
                                 pname="GHB-1", save_flows=True)
        flopy.mf6.ModflowGwfdrng(gwf, elev=arr([(c, GR_DRN[0]) for c in drn]), cond=arr([(c, GR_DRN[1]) for c in drn]),
                                 pname="DRN-1", save_flows=True)
    else:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[c, v] for c, v in chd], pname="CHD-1", save_flows=True)
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data={k: [[c, s, GR_RIV_COND, GR_RIV_RBOT] for c in riv]
                                                         for k, s in enumerate(GR_RIV_STAGE)}, pname="RIV-1",
                                save_flows=True)
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[c, q] for c, q in GR_WELLS], pname="WEL-1", save_flows=True)
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[c, *GR_GHB] for c in ghb], pname="GHB-1", save_flows=True)
        flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=[[c, *GR_DRN] for c in drn], pname="DRN-1", save_flows=True)
    _oc(gwf)
    return sim


# ================================================================ obs
OBS_GWF = [("h_well", "head", OB_WELL), ("h_east", "head", (0, 10, 13)), ("dd_well", "drawdown", OB_WELL),
           ("q_5_6", "flow-ja-face", (0, 10, 5), (0, 10, 6)), ("q_6_5", "flow-ja-face", (0, 10, 6), (0, 10, 5))]


def build_obs(ws, variant="main", plant=None):
    n = OB_N
    sim, gwf = _sim(ws, [(1.0, 1, 1.0), (2.0, 8, 1.2)])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=OB_D, delc=OB_D, top=10.0, botm=0.0)
    x = np.arange(n) * OB_D + OB_D / 2
    # PITFALL: a "drawdown" obs is strt - h (P17), not relative to the steady period-1 heads.
    flopy.mf6.ModflowGwfic(gwf, strt=np.tile(20.0 - 0.8 * (x - x[0]) / (x[-1] - x[0]), (n, 1))[None])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, save_flows=True)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-4, steady_state={0: True}, transient={1: True}, save_flows=True)
    chd = flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, r, 0), 20.0] for r in range(n)] +
                                  [[(0, r, n - 1), 19.2] for r in range(n)], pname="CHD-1", save_flows=True)
    wel = flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [[OB_WELL, OB_Q]]}, pname="WEL-1", save_flows=True)
    c, st, cd, rb = OB_RIV
    riv = flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[[c, st, cd, rb]], pname="RIV-1", save_flows=True)
    # PITFALL: DIGITS truncates the csv (default = full precision ~16 digits; DIGITS 4 -> 0.005 m error, P20).
    dig = {"digits": 4} if plant == "digits4" else {}
    chd.obs.initialize(filename=f"{GWF}.chd.obs", continuous={"chd.obs.csv": [("chd_w5", "chd", (0, 5, 0)),
                                                                          ("chd_e5", "chd", (0, 5, n - 1))]}, **dig)
    wel.obs.initialize(filename=f"{GWF}.wel.obs", continuous={"wel.obs.csv": [("q_well", "wel", OB_WELL)]}, **dig)
    # PITFALL: an obs on a cell without that boundary writes 3.0e30, no error (P21).
    rcell = (0, 3, 14) if plant == "obs_no_boundary" else c
    riv.obs.initialize(filename=f"{GWF}.riv.obs", continuous={"riv.obs.csv": [("q_riv", "riv", rcell)]}, **dig)
    # PITFALL: flow-ja-face(ID, ID2) > 0 = INTO ID from ID2 (P18); package obs > 0 = into the aquifer.
    flopy.mf6.ModflowUtlobs(gwf, filename=f"{GWF}.obs", continuous={f"{GWF}.obs.csv": OBS_GWF}, **dig)
    _oc(gwf)
    return sim


BUILD = {"tvk": build_tvk, "tvs": build_tvs, "arrays": build_arrays, "grid": build_grid, "obs": build_obs}
TWINS = {"tvk": ["twin_base", "twin_zone"], "tvs": ["twin_restart"], "arrays": ["twin_list"], "grid": ["twin_list"],
         "obs": []}
EXE = "mf6"


def run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        # PITFALL: never swallow this; the error is at the end of mfsim.lst / buff.
        raise RuntimeError("MF6 failed:\n" + "\n".join(buff[-25:]))
    return sim


def heads(ws):
    return flopy.utils.HeadFile(str(Path(ws) / f"{GWF}.hds")).get_alldata()


def build_all(ws, exe, mode, plant=None, twins=True):
    """Build and run the main model in ws and its twins in ws/twin_*; return {name: ws}."""
    global EXE
    EXE = exe
    ws = Path(ws)
    run(BUILD[mode](ws, "main", plant))
    out = {"main": ws}
    if twins:
        for t in TWINS[mode]:
            kw = {}
            if mode == "tvs":
                kw["strt"] = heads(ws)[TVS_PER[1] - 1]       # heads at the end of period 1
            run(BUILD[mode](ws / t, t, **kw))
            out[t] = ws / t
    return out


def compare(mode, wss):
    """[(label, max |difference|)] between the main model and its twins."""
    h = heads(wss["main"])
    out = []
    if mode == "tvk":
        b, z = heads(wss["twin_base"])[0], heads(wss["twin_zone"])[0]
        out += [("period 1 heads vs twin_base", np.abs(h[0] - b).max()),
                ("period 2 heads vs twin_zone (TVK at the period start)", np.abs(h[1] - z).max()),
                ("period 3 heads vs twin_zone (empty TVK block: persists)", np.abs(h[2] - z).max())]
    elif mode == "tvs":
        r = heads(wss["twin_restart"])
        n = TVS_PER[1]
        out.append(("period 2 heads vs twin_restart (STO ss = SS2), every step", np.abs(h[n:] - r).max()))
    elif mode in ("arrays", "grid"):
        t = heads(wss["twin_list"])
        out.append(("heads vs twin_list", np.abs(h - t).max()))
        a = flopy.utils.CellBudgetFile(str(wss["main"] / f"{GWF}.cbc"), precision="double")
        b = flopy.utils.CellBudgetFile(str(wss["twin_list"] / f"{GWF}.cbc"), precision="double")
        names = {"arrays": [("RCHA", "RCH"), ("EVTA", "EVT"), ("CHD", "CHD")],
                 "grid": [(x, x) for x in ("CHD", "RIV", "WEL", "GHB", "DRN")]}[mode]
        for ta, tb in names:
            qa = [float(np.sum(d["q"])) for d in a.get_data(text=ta)]
            qb = [float(np.sum(d["q"])) for d in b.get_data(text=tb)]
            out.append((f"budget {ta} vs list {tb} (every period)", float(np.max(np.abs(np.subtract(qa, qb))))))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="tvk", choices=list(BUILD))
    ap.add_argument("--ws", default="props_ws")
    ap.add_argument("--exe", default="mf6")
    ap.add_argument("--no-twins", action="store_true", help="build only the main model")
    a = ap.parse_args()
    wss = build_all(a.ws, a.exe, a.mode, twins=not a.no_twins)
    for label, d in ([] if a.no_twins else compare(a.mode, wss)):
        print(f"  {label}: max |diff| = {d:.3e}")
    h = heads(a.ws)[-1]
    act = h[np.abs(h) < 1e29]
    print(f"mode={a.mode}  final head: min={act.min():.4f} max={act.max():.4f}")


if __name__ == "__main__":
    main()
