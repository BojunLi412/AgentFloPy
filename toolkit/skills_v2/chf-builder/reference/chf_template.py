"""EXPERIMENTAL CHF (channel flow, diffusive wave) template. Verified on MF6 nightly 6.9.0.dev0+67116fb with
flopy 3.11.0 (every mode: Normal termination and check_chf.py PASS). The MF6 6.8.1 RELEASE build refuses CHF
("CHF is still under development", P10): with it this template only writes and loader-checks the input.
Copy and edit.

flopy 3.11 has no CHF classes: CHF files are written as text (tools_chf.py); GWF uses flopy.
Units: m and DAYS. Flow m3/d (m3/s x 86400); Manning n in s/m^(1/3) with DFW TIME_CONVERSION 86400.
Numbering: CHF cells / vertices / cross sections are 1-based in every file.

Modes (results on the nightly, details.md):
  "uniform"  50 cells x 100 m prismatic channel, w 10 m, S 0.001, n 0.035, FLW 1 m3/s at cell 1, steady.
             --outlet zdg (normal depth; default) | cdb (critical depth) | chd (fixed stage at normal depth)
             --section wide (no CXS: R = d, depth 0.2669567 m) | rect (walled CXS: R = A/P, 0.2726878 m)
             -> depth vs Manning normal depth to 1e-11; CDB outlet depth vs critical depth 0.1006 m (0.012 %)
  "wave"     200 cells x 100 m, steady base flow 2 m3/s, then a triangular pulse to 3 m3/s (1 h up, 1 h down;
             10-min FLW periods, 0.5-min steps, CENTRAL_IN_SPACE) -> face flow at x = 10 km vs Hayami:
             peak time 4.025 vs 4.033 h, peak rise 0.961 of Hayami (P7)
  "network"  two tributaries (10 cells, 0.6 and 0.4 m3/s) join at ONE shared vertex; 20-cell main stem, ZDG,
             steady -> outlet = 1.0 m3/s, junction balance, cross-flow between the tributary ends (P2)
  "coupled"  20-cell channel over the middle row of a 3-row GWF, CHF6-GWF6 with FIXED_CONDUCTANCE
             (C = bedleak*w*L = 1000 m2/d per cell) -> exchange = C(stage - h) to 5e-8; vs the GWF + SFR twin
             (sfr_twin/) and RIV at the SFR stage (riv_twin/): 0.065 %
             --regime gaining (side heads 1 m above normal stage) | losing (side heads 0.1 m above the bed)

Run:  python chf_template.py --mode uniform --ws WS [--exe MF6] [--outlet zdg|cdb|chd] [--section wide|rect]
      --exe defaults to the nightly (tools_chf.NIGHTLY_EXE) when it exists, else the release .bin/mf6, which
      prints "release-gate: input accepted, CHF NOT RUN (a develop/nightly MF6 is needed)".
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tools_chf as T  # noqa: E402

# ---------------------------------------------------------------- inputs (m, d)
W = 10.0                 # m channel width (DISV1D WIDTH; also ZDG/CDB width before their conversion)
S0 = 1.0e-3              # - bed slope (BOTTOM drops S0 per m along the channel)
MANN = 0.035             # s/m^(1/3), the usual SI tables
TIME_CONV = 86400.0      # PITFALL P1: model in DAYS -> DFW TIME_CONVERSION 86400 (s per model time unit)
Q1 = 86400.0             # m3/d (= 1 m3/s)
Z_UP = 10.0              # m channel bottom at x = 0
NAME = "chf"
RECT = [[(0.0, 1.0, 1.0), (0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, 1.0, 1.0)]]   # xfraction, height, manfraction
# uniform
N_U, DX_U = 50, 100.0
# wave
N_W, DX_W = 200, 100.0
QB_W, QP_W = 2 * 86400.0, 3 * 86400.0      # base and peak inflow, m3/d
T_RISE_H, T_FALL_H, T_END_H = 1.0, 2.0, 12.0   # hours: rise to peak, back to base, end of the transient part
PER_MIN, DT_MIN = 10.0, 0.5                # FLW period length and time step, minutes (Courant 0.54 at dx 100 m)
CENTRAL_W = True                           # PITFALL P7: default upstream weighting adds ~c*dx/2 numerical diffusion
X_OBS_W = 10000.0                          # m, observation face (cell 100 -> 101)
# network
N_TRIB, N_MAIN, DX_N = 10, 20, 100.0
QA, QB = 0.6 * 86400.0, 0.4 * 86400.0
# coupled
N_C, DX_C, DELC_C = 20, 100.0, 100.0
K_AQ, TOP_AQ, BOT_AQ = 10.0, 10.0, -10.0   # m/d, m, m (confined, icelltype 0)
BEDLEAK = 1.0                              # 1/d = K_bed / b_bed
Z_UP_C = 9.0                               # m channel bottom at x = 0 (below the aquifer top 10 m)


def bottoms(n, dx, z0=None, s=None, x0=0.0):
    # v2.7: module globals read at CALL time (as olf_template: step 2b ESW02), so O.S0 = ... set by an importing
    # script reaches every use
    z0 = Z_UP if z0 is None else z0
    s = S0 if s is None else s
    return [z0 - s * (x0 + dx * (i + 0.5)) for i in range(n)]


def chf_files(ws, n, verts, cells, bot, strt, flw, outlet, sto, idcxs=None, cxs=None, qout=False, central=False):
    """Write the CHF name file and packages. flw: {kper: rows}; outlet: (ftype, {kper: rows});
    sto: {kper: steady|transient}."""
    oft, orows = outlet
    otag = oft[:-1].lower()
    pl = [("DISV1D6", f"{NAME}.disv1d", "disv1d"), ("DFW6", f"{NAME}.dfw", "dfw")]
    pk = {f"{NAME}.disv1d": T.disv1d_text(verts, cells, bot, W),
          # PITFALL P1: TIME_CONVERSION 86400 (model in days, n in s/m^(1/3)); it converts DFW only (P12).
          f"{NAME}.dfw": T.dfw_text(MANN, n, idcxs=idcxs, time_conversion=TIME_CONV, central_in_space=central),
          # PITFALL P3: STRT is a STAGE (elevation), not a depth; STRT below BOTTOM fails to converge.
          f"{NAME}.ic": T.ic_text(strt, n),
          f"{NAME}.sto": T.sto_text(sto),
          f"{NAME}.flw": T.list_text("FLW6", flw),
          # PITFALL P12: ZDG ROUGH = n / TIME_CONV and CDB WIDTH x TIME_CONV (they ignore DFW TIME_CONVERSION):
          # use T.zdg_row / T.cdb_row. PITFALL P4: ZDG/CDB IDCXS = the DFW IDCXS of that cell.
          f"{NAME}.{otag}": T.list_text(oft, orows),
          # PITFALL P8: OC saves STAGE (HEAD is rejected); QOUTFLOW holds the stage in this nightly, not a flow.
          f"{NAME}.oc": T.oc_text(NAME, qoutflow=qout)}
    if cxs is not None:
        pl.append(("CXS6", f"{NAME}.cxs", "cxs"))
        pk[f"{NAME}.cxs"] = T.cxs_text(cxs)
    pl += [("IC6", f"{NAME}.ic", "ic"), ("STO6", f"{NAME}.sto", "sto"), ("FLW6", f"{NAME}.flw", "flw"),
           (oft, f"{NAME}.{otag}", otag), ("OC6", f"{NAME}.oc", "oc")]
    pk[f"{NAME}.nam"] = T.nam_text(NAME, pl)
    T.write_chf_model(ws, NAME, pk)


def zdg_outlet(n, idcxs=0):
    return ("ZDG6", {1: [T.zdg_row(n, W, S0, MANN, idcxs, TIME_CONV)]})


def build_uniform(ws: Path, outlet: str = "zdg", section: str = "wide") -> dict:
    n, dx = N_U, DX_U
    verts, cells = T.line_geometry(n, dx)          # PITFALL P2: cell i = (vertex i, vertex i+1), upstream first
    bot = bottoms(n, dx)
    d_w = T.normal_depth(Q1, MANN, W, S0, TIME_CONV, "wide")
    d_r = T.normal_depth(Q1, MANN, W, S0, TIME_CONV, "rect")
    # PITFALL P4: no CXS -> R = d (wide); a CXS with walls -> R = A/P. Choose the section deliberately.
    cxs, idc = (RECT, 1) if section == "rect" else (None, None)
    dn = d_r if section == "rect" else d_w
    idcz = 1 if section == "rect" else 0
    if outlet == "zdg":
        out = zdg_outlet(n, idcz)
        d_out = dn
    elif outlet == "cdb":
        out = ("CDB6", {1: [T.cdb_row(n, W, idcz, TIME_CONV)]})
        d_out = T.critical_depth(Q1, W)
    else:
        out = ("CHD6", {1: [(n, bot[-1] + dn)]})
        d_out = dn
    chf_files(ws, n, verts, cells, bot, [b + dn for b in bot], {1: [(1, Q1)]}, out, {1: "steady"}, idcxs=idc, cxs=cxs)
    T.write_sim(ws, NAME, [(1.0, 1, 1.0)])
    return {"mode": "uniform", "outlet": outlet, "section": section, "q": Q1, "depth_wide": d_w, "depth_rect": d_r,
            "depth_normal": dn, "depth_outlet": d_out, "cells_checked": [10, 25],
            "critical_depth": T.critical_depth(Q1, W), "manning": "rect" if section == "rect" else "wide"}


def wave_inflow():
    """Piecewise-constant (PER_MIN periods) triangular pulse QB_W -> QP_W -> QB_W; value at mid-period."""
    q = []
    nper = int(round(T_END_H * 60 / PER_MIN))
    for k in range(nper):
        tm = (k + 0.5) * PER_MIN / 60
        if tm < T_RISE_H:
            f = tm / T_RISE_H
        elif tm < T_FALL_H:
            f = (T_FALL_H - tm) / (T_FALL_H - T_RISE_H)
        else:
            f = 0.0
        q.append(QB_W + f * (QP_W - QB_W))
    return q


def build_wave(ws: Path) -> dict:
    n, dx = N_W, DX_W
    verts, cells = T.line_geometry(n, dx)
    bot = bottoms(n, dx)
    d0 = T.normal_depth(QB_W, MANN, W, S0, TIME_CONV)
    qin = wave_inflow()
    nstp = int(round(PER_MIN / DT_MIN))
    per = [(1.0, 1, 1.0)] + [(PER_MIN / 1440, nstp, 1.0)] * len(qin)
    flw = {1: [(1, QB_W)]}
    for h, q in enumerate(qin):
        flw[h + 2] = [(1, q)]
    # PITFALL P7: period 1 STEADY at the base flow, then TRANSIENT (STO carries over); dt and dx small and
    # CENTRAL_IN_SPACE, else numerical diffusion cuts the peak rise (0.776 of Hayami at 2 min / 200 m upstream).
    chf_files(ws, n, verts, cells, bot, [b + d0 for b in bot], flw, zdg_outlet(n),
              {1: "steady", 2: "transient"}, qout=True, central=CENTRAL_W)
    T.write_sim(ws, NAME, per, T.ims_text(outer_dvclose=1e-5))
    qm = 0.5 * (QB_W + QP_W)
    c = T.celerity(qm, MANN, W, S0, TIME_CONV)
    dif = T.diffusivity(qm, W, S0)
    dt = 1 / 24 / 60                                     # 1-min reference grid (d)
    t = np.arange(0, T_END_H / 24 + 1e-12, dt)
    qin_t = np.array([QB_W] + [qin[min(int(tt * 1440 / PER_MIN - 1e-9), len(qin) - 1)] for tt in t[1:]])
    qout = T.hayami_outflow(t, qin_t, X_OBS_W, c, dif)
    ip = int(np.argmax(qout))
    cf = int(round(X_OBS_W / dx))
    return {"mode": "wave", "x_obs": X_OBS_W, "cell_from": cf, "cell_to": cf + 1, "t0": 1.0,
            "celerity_m_per_d": c, "diffusivity_m2_per_d": dif, "courant": c * DT_MIN / 1440 / dx,
            "t_peak_in_d": T_RISE_H / 24, "t_peak_hayami_d": float(t[ip]),
            "t_peak_kinematic_d": T_RISE_H / 24 + X_OBS_W / c, "q_peak_in": max(qin),
            "q_peak_hayami": float(qout[ip]), "q_base": QB_W, "dt_d": DT_MIN / 1440,
            "pulse_volume": float(sum(q - QB_W for q in qin) * PER_MIN / 1440)}


def build_network(ws: Path) -> dict:
    # PITFALL P2: the junction is ONE vertex number shared by the last cell of each tributary and the first main
    # cell; all cells at that vertex are connected to EACH OTHER (tributary ends exchange water directly).
    L = N_TRIB * DX_N
    a = math.sqrt(0.5)
    verts, cells, bot = [], [], []
    xj, yj = L * a, 0.0                                  # junction
    for sgn in (+1, -1):                                 # tributary A from (0, +L a), B from (0, -L a)
        v0 = len(verts) + 1
        for k in range(N_TRIB):
            verts.append((k * DX_N * a, sgn * (L - k * DX_N) * a))
        cells += [(v0 + k, v0 + k + 1) for k in range(N_TRIB - 1)]
        cells.append((v0 + N_TRIB - 1, 2 * N_TRIB + 1))   # last tributary cell ends AT the junction vertex
        bot += bottoms(N_TRIB, DX_N, Z_UP)
    verts.append((xj, yj))                               # vertex 2*N_TRIB + 1 = junction
    vj = len(verts)
    for k in range(1, N_MAIN + 1):
        verts.append((xj + k * DX_N, yj))
    cells += [(vj + k, vj + k + 1) for k in range(N_MAIN)]
    bot += bottoms(N_MAIN, DX_N, Z_UP, S0, x0=L)
    n = len(cells)
    qm = QA + QB
    dA, dB, dM = (T.normal_depth(q, MANN, W, S0, TIME_CONV) for q in (QA, QB, qm))
    strt = [b + (dA if i < N_TRIB else dB if i < 2 * N_TRIB else dM) for i, b in enumerate(bot)]
    chf_files(ws, n, verts, cells, bot, strt, {1: [(1, QA), (N_TRIB + 1, QB)]}, zdg_outlet(n), {1: "steady"})
    T.write_sim(ws, NAME, [(1.0, 1, 1.0)])
    return {"mode": "network", "q_a": QA, "q_b": QB, "q_out": qm, "depth_a": dA, "depth_b": dB, "depth_main": dM,
            "branch_a_face": [5, 6], "branch_b_face": [N_TRIB + 5, N_TRIB + 6],
            "main_face": [2 * N_TRIB + 10, 2 * N_TRIB + 11],
            "junction_cells": [N_TRIB, 2 * N_TRIB, 2 * N_TRIB + 1]}


def _gwf(sim_ws: Path, exe: str, h_side):
    import flopy
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(sim_ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    # PITFALL P6: CHF and GWF must share ONE IMS solution (add_chf_to_mfsim puts CHF on the GWF IMS line).
    flopy.mf6.ModflowIms(sim, complexity="COMPLEX", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=3, ncol=N_C, delr=DX_C, delc=DELC_C, top=TOP_AQ, botm=BOT_AQ)
    flopy.mf6.ModflowGwfic(gwf, strt=float(np.mean(h_side)))
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K_AQ)
    chd = [[(0, i, j), h_side[j]] for i in (0, 2) for j in range(N_C)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD-1")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    return sim, gwf


def build_coupled(ws: Path, exe: str, regime: str = "gaining") -> dict:
    import flopy
    bot = bottoms(N_C, DX_C, Z_UP_C)
    d0 = T.normal_depth(Q1, MANN, W, S0, TIME_CONV)
    # PITFALL P13: keep h above the channel bed: CHF has NO bottom cap (exchange C(stage - h) grows without limit)
    # and a channel that runs dry over a deep water table has stage below the bed and a 159-200 % budget error.
    h_side = [b + (d0 + 1.0 if regime == "gaining" else 0.1) for b in bot]
    cond = BEDLEAK * W * DX_C
    sim, _ = _gwf(ws, exe, h_side)
    sim.write_simulation(silent=True)
    verts, cells = T.line_geometry(N_C, DX_C, y0=1.5 * DELC_C)    # channel along the middle row's centre line
    chf_files(ws, N_C, verts, cells, bot, [b + d0 for b in bot], {1: [(1, Q1)]}, zdg_outlet(N_C), {1: "steady"})
    # PITFALL P6: FIXED_CONDUCTANCE -> C = BEDLEAK * CFACT (cfact = w * L, m2). Without it C = BEDLEAK*CFACT*WIDTH
    # (cfact = L): the template cfact would then give 10 x the flow. GWF cellid (layer, row, col), written 1-based.
    rows = [(j + 1, (0, 1, j), BEDLEAK, W * DX_C) for j in range(N_C)]
    (ws / "sim.chfgwf").write_text(T.exchange_text(rows, fixed_conductance=True))
    T.add_chf_to_mfsim(ws, NAME, "gwf", "sim.chfgwf")    # PITFALL: after write_simulation (flopy rewrites mfsim.nam)
    # ---- verified twin: GWF + SFR (sfr-builder conventions: rtp = channel bottom, C = rhk*rwid*rlen/rbth)
    sws = ws / "sfr_twin"
    sim2, gwf2 = _gwf(sws, exe, h_side)
    # PITFALL (sfr-builder P11): connection + = upstream reach, - = downstream reach
    conn = [[j] + ([-(j + 1)] if j < N_C - 1 else []) + ([j - 1] if j > 0 else []) for j in range(N_C)]
    pdata = [(j, (0, 1, j), DX_C, W, S0, bot[j], 1.0, BEDLEAK, MANN, len(conn[j]) - 1, 1.0, 0) for j in range(N_C)]
    flopy.mf6.ModflowGwfsfr(gwf2, pname="SFR-1", time_conversion=TIME_CONV, nreaches=N_C, packagedata=pdata,
                            connectiondata=conn, perioddata={0: [(0, "INFLOW", Q1)]}, save_flows=True,
                            budget_filerecord="gwf.sfr.cbc", stage_filerecord="gwf.sfr.stg")
    sim2.write_simulation(silent=True)
    return {"mode": "coupled", "regime": regime, "q": Q1, "cond_per_cell": cond, "depth0": d0,
            "bottom": bot, "h_side": h_side, "twin": "sfr_twin, riv_twin"}


def run_twins(ws: Path, exe: str, exp: dict) -> dict:
    """Run the SFR twin, then a RIV twin at the SFR stage (GWF only: they run on any MF6 build)."""
    import flopy
    sws = ws / "sfr_twin"
    st, msg = T.run_mf6(sws, exe)
    if st != "normal":
        raise RuntimeError(f"SFR twin failed: {msg}")
    stg = flopy.utils.HeadFile(str(sws / "gwf.sfr.stg"), text="STAGE").get_data().ravel()
    leak_sfr = float(flopy.utils.CellBudgetFile(str(sws / "gwf.cbc")).get_data(text="SFR")[-1]["q"].sum())
    rws = ws / "riv_twin"
    sim3, gwf3 = _gwf(rws, exe, exp["h_side"])
    flopy.mf6.ModflowGwfriv(gwf3, pname="RIV-1", stress_period_data=[
        [(0, 1, j), float(stg[j]), exp["cond_per_cell"], exp["bottom"][j] - 1.0] for j in range(N_C)])
    sim3.write_simulation(silent=True)
    st, msg = T.run_mf6(rws, exe)
    if st != "normal":
        raise RuntimeError(f"RIV twin failed: {msg}")
    leak_riv = float(flopy.utils.CellBudgetFile(str(rws / "gwf.cbc")).get_data(text="RIV")[-1]["q"].sum())
    exp.update({"sfr_stage": [float(x) for x in stg], "exchange_sfr_twin": leak_sfr, "exchange_riv_twin": leak_riv,
                "exchange_sign": "+ = channel -> aquifer (GWF side, losing)"})
    return exp


def build(ws, exe: str, mode: str, regime: str = "gaining", outlet: str = "zdg", section: str = "wide") -> dict:
    ws = Path(ws)
    ws.mkdir(parents=True, exist_ok=True)
    if mode == "uniform":
        exp = build_uniform(ws, outlet, section)
    elif mode == "wave":
        exp = build_wave(ws)
    elif mode == "network":
        exp = build_network(ws)
    elif mode == "coupled":
        exp = build_coupled(ws, exe, regime)
    else:
        raise ValueError(mode)
    (ws / "expected.json").write_text(json.dumps(exp, indent=1))
    return exp


def run(ws, exe: str) -> tuple[str, str]:
    """Run the CHF simulation (+ the twins in coupled mode). Status: normal | release-gate | error."""
    ws = Path(ws)
    exp = json.loads((ws / "expected.json").read_text())
    if exp["mode"] == "coupled":
        exp = run_twins(ws, exe, exp)
        (ws / "expected.json").write_text(json.dumps(exp, indent=1))
    # PITFALL P10: a release MF6 build stops here with "CHF is still under development"; that is not an input error.
    return T.run_mf6(ws, exe)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="uniform", choices=["uniform", "wave", "network", "coupled"])
    ap.add_argument("--regime", default="gaining", choices=["gaining", "losing"])
    ap.add_argument("--outlet", default="zdg", choices=["zdg", "cdb", "chd"])
    ap.add_argument("--section", default="wide", choices=["wide", "rect"])
    ap.add_argument("--ws", default="chf_ws")
    ap.add_argument("--exe", default=T.default_exe())
    a = ap.parse_args()
    exp = build(a.ws, a.exe, a.mode, a.regime, a.outlet, a.section)
    st, msg = run(a.ws, a.exe)
    if st == "error":
        raise SystemExit("MF6 failed:\n" + msg)
    if st == "release-gate":
        print(f"mode={a.mode}: release-gate: input accepted, CHF NOT RUN. {msg}")
    else:
        print(f"mode={a.mode}: normal termination ({a.exe})")
    print(json.dumps({k: v for k, v in exp.items() if not isinstance(v, list)}, indent=1))


if __name__ == "__main__":
    main()
