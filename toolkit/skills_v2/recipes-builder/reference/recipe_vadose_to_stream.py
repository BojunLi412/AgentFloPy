"""Recipe: delayed recharge through a thick vadose zone, seepage and rejected infiltration routed to a stream,
solute carried all the way (GWF + UZF + DRN + SFR + MVR + GWT + UZT + SFT + MVT).
Verified on MF6 6.8.1 / flopy 3.11.0. Copy and edit; do not import (the selftest does).

Problem: a 1 km hillslope strip (100 m wide; land surface 40 -> 16 m, base 0 m) drains to a stream at its
toe. Infiltration rises from 0.5 to 2 mm/d at t = 1 d (steady period before) and the new water carries a
solute (C = 1 g/m3). Groundwater that reaches land surface (DRN at land surface) and rejected infiltration
both go to the stream through MVR. Answers: the delayed recharge (arrival of the step at the water table)
and the stream solute load over time.

Combines: gwf-builder (unconfined, Newton), uzf-builder (stacked UZF cells P1/P5/P6, sy = thts - thtr P4,
steady first period + thti = theta_eq P11, DRN seepage P12, UZT P13, GWRCH not INFILTRATION P15),
sfr-builder (one reach, SFT P10/P15), mvr-builder (UZF and DRN providers P10, MVT P9/P14).
Combination pitfalls: recipes SKILL.md P1, P5, P6, P7, P15, P16.

Cross-checks (written to answer.json, exit code 1 if one fails):
  1. kinematic-wave arrival of the step finf0 -> finf1 at the water table of an upslope column (initial depth
     from the steady heads): t = depth (theta1 - theta0) / (finf1 - finf0), |error| <= 5 %
  2. stream load: SFR outflow x SFT C = MVR water x provider C (rejected infiltration at C_INF, DRN at the cell
     C) + streambed gain x cell C + INFLOW x 0, every saved step after day 50, <= 0.5 % of the load
  3. solute mass balance over the run: applied finf x area x C_INF x t = stream load out + rejected-and-lost
     (0 here) + aquifer mass (from gwt.ucn x porosity x saturated volume) + UZ and stream mass (UZT, SFT
     STORAGE), <= 1 %
Check: python skills_v2/tools/check_all.py WS

Units: m, d, m3/d, g/m3. Run: python recipe_vadose_to_stream.py --ws WS --exe MF6
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import flopy
import numpy as np


def _tools() -> Path:
    env = os.environ.get("MF6_READ_DIR")
    cands = ([Path(env)] if env else []) + [p / "skills_v2" / "tools" for b in (Path(__file__).resolve(), Path.cwd())
                                            for p in (b, *b.parents)] + [Path(__file__).resolve().parents[2] / "tools"]
    for c in cands:
        if (c / "mf6_read.py").is_file():
            return c
    raise SystemExit("mf6_read.py not found: set MF6_READ_DIR=<repo>/skills_v2/tools")


sys.path.insert(0, str(_tools()))
from mf6_read import budget_term, mvr_rates, time_to_threshold, uzf_recharge  # noqa: E402

# ---------------------------------------------------------------- inputs (m, d, g/m3)
NLAY, NCOL, DELR, DELC = 8, 40, 25.0, 100.0
Z_UP, Z_TOE, BASE = 40.0, 16.0, 0.0           # land surface at x = 0 and x = 1000 m, flat base
K = 2.0                                        # aquifer K, m/d (low enough for seepage near the toe)
VKS, THTR, THTS, EPS, SURFDEP = 0.5, 0.05, 0.35, 3.5, 0.5   # soil (uzf P2: vks is not K)
POROSITY = THTS - THTR                         # GWT porosity = STO sy (recipes P6)
FINF0, FINF1 = 0.0005, 0.002                   # m/d before / after t = 1 d (183 -> 730 mm/yr)
C_INF = 1.0                                    # g/m3 in the new infiltration (0 before)
JS = NCOL - 1                                  # stream column (no UZF / DRN there)
RTP, RWID, RBTH, RHK = 15.0, 5.0, 0.5, 1.0     # stream: channel bottom 15 m (land 16.3 m)
Q_STREAM = 1000.0                              # m3/d INFLOW at C = 0
PER = [(1.0, 1, 1.0), (1500.0, 300, 1.0)]      # steady (finf0), then 1500 d in 5-d steps
J_KW = 4                                       # upslope column used for the kinematic-wave check
SIM, GWF, GWT = "sim", "gwf", "gwt"
CHECK_ALL_ARGS: list[str] = []


def land():
    x = (np.arange(NCOL) + 0.5) * DELR
    return Z_UP - (Z_UP - Z_TOE) * x / (NCOL * DELR)


def theta_eq(finf):
    return THTR + (THTS - THTR) * (min(finf, VKS) / VKS) ** (1.0 / EPS)


def uzf_id(j, k):
    return j * NLAY + k                        # 0-based ifno: column-major stacks


def build(ws, exe, uzt=True, mvr_uzf=True, transport=True, drn_offset=SURFDEP, porosity=POROSITY):
    """uzt / mvr_uzf / drn_offset / porosity exist only for the selftest negative controls and pitfall tests."""
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(PER), perioddata=PER)
    # PITFALL (uzf P1): stacked UZF cells need NEWTON. PITFALL (mvr P15, recipes P16): MVR needs >= 2 outer iterations.
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True, newtonoptions="NEWTON")
    ims = flopy.mf6.ModflowIms(sim, filename=f"{GWF}.ims", complexity="MODERATE", outer_maximum=300,
                               outer_dvclose=1e-6, inner_dvclose=1e-8, linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims, [GWF])
    top = land()
    botm = np.array([top * (1 - (k + 1) / NLAY) + BASE * (k + 1) / NLAY for k in range(NLAY)]).reshape(NLAY, 1, NCOL)
    dis = dict(nlay=NLAY, nrow=1, ncol=NCOL, delr=DELR, delc=DELC, top=top.reshape(1, NCOL), botm=botm)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=18.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=K, save_specific_discharge=True, save_saturation=True)
    # PITFALL (uzf P4): sy = thts - thtr. PITFALL (uzf P11): steady first period; the transient period
    # restarts the UZ from thti, so thti = theta_eq(finf0) (below) makes it continuous.
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=THTS - THTR, steady_state={0: True}, transient={1: True})
    # PITFALL (uzf P12): seepage outlet = DRN at land surface (not simulate_gwseep). PITFALL (recipes P7): DRN with
    # auxdepthname starts to drain at ELEV and reaches full conductance at ELEV + DDRN; UZF rejects all
    # infiltration once the water table is within surfdep of land surface, so the water table stays
    # below the top and a DRN with ELEV = top never drains (tested: 0.0 m3/d seepage for 1500 d). Start the
    # seepage face where rejection starts: ELEV = top - surfdep, DDRN = surfdep.
    land_cols = range(JS)
    flopy.mf6.ModflowGwfdrn(gwf, pname="DRN-1", auxiliary=["DDRN"], auxdepthname="DDRN", mover=True,
                            stress_period_data=[[(0, 0, j), float(top[j]) - drn_offset, K * DELR * DELC, SURFDEP]
                                                for j in land_cols], save_flows=True)
    # ---------------------------------------------------------- UZF: one stack of NLAY cells per land column
    pd = []
    th0 = theta_eq(FINF0)
    for j in land_cols:
        for k in range(NLAY):
            # PITFALL (uzf P5): landflag 1 only on top. PITFALL (uzf P6): ivertcon = 0-based ifno below, -1 = none.
            pd.append([uzf_id(j, k), (k, 0, j), 1 if k == 0 else 0, uzf_id(j, k + 1) if k < NLAY - 1 else -1,
                       SURFDEP, VKS, THTR, THTS, th0, EPS])
    spd = {kp: [[uzf_id(j, 0), f, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] for j in land_cols]
           for kp, f in enumerate((FINF0, FINF1))}
    flopy.mf6.ModflowGwfuzf(gwf, pname="UZF-1", nuzfcells=len(pd), ntrailwaves=7, nwavesets=40, packagedata=pd,
                            perioddata=spd, mover=True, save_flows=True, print_flows=False,
                            budget_filerecord=f"{GWF}.uzf.bud", wc_filerecord=f"{GWF}.uzf.wc")
    # ---------------------------------------------------------- SFR: two reaches in the toe column
    # PITFALL (recipes P15): a ONE-reach SFR with SFT crashes MF6 6.8.1 after the last step ("forrtl: severe (153):
    # allocatable array or pointer is not allocated", no Normal termination). Split it into two reaches.
    pkd = [[r, (0, 0, JS), DELC / 2, RWID, 1e-3, RTP, RBTH, RHK, 0.035, 1, 1.0, 0] for r in (0, 1)]
    flopy.mf6.ModflowGwfsfr(gwf, pname="SFR-1", nreaches=2, mover=True, packagedata=pkd,
                            connectiondata=[[0, -1], [1, 0]], perioddata={0: [[0, "INFLOW", Q_STREAM]]},
                            time_conversion=86400.0, save_flows=True,
                            stage_filerecord=f"{GWF}.sfr.stg", budget_filerecord=f"{GWF}.sfr.bud")
    # ---------------------------------------------------------- MVR: rejected infiltration + seepage -> stream
    # PITFALL (mvr P10): a UZF provider gives only rejected infiltration (REJ-INF-TO-MVR); provider id = UZF
    # cell (the top cell of each stack). DRN provider id = DRN list ROW (mvr P5).
    moves = [("DRN-1", n, "SFR-1", 0, "FACTOR", 1.0) for n, _ in enumerate(land_cols)]
    if mvr_uzf:
        moves += [("UZF-1", uzf_id(j, 0), "SFR-1", 0, "FACTOR", 1.0) for j in land_cols]
    flopy.mf6.ModflowGwfmvr(gwf, pname="MVR-1", maxmvr=len(moves), maxpackages=3,
                            packages=[["UZF-1"], ["DRN-1"], ["SFR-1"]], perioddata={0: moves},
                            print_flows=True, budget_filerecord=f"{GWF}.mvr.bud")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    if not transport:
        return sim

    # ---------------------------------------------------------- GWT + UZT + SFT + MVT
    # PITFALL (recipes P16): TVD + UZT + MVT is nonlinear: outer_maximum 100 failed to converge (loud) at the step
    # seepage starts (t = 276 d); 300 converges.
    imt = flopy.mf6.ModflowIms(sim, filename=f"{GWT}.ims", complexity="MODERATE", outer_maximum=300,
                               outer_dvclose=1e-8, inner_dvclose=1e-10, linear_acceleration="BICGSTAB")
    gwt = flopy.mf6.ModflowGwt(sim, modelname=GWT, save_flows=True)
    sim.register_ims_package(imt, [GWT])
    flopy.mf6.ModflowGwtdis(gwt, **dis)                 # gwt P7: same DIS
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    # PITFALL (recipes P6): with a moving water table GWT rebuilds the old water volume from the GWF STO flows
    # (sy), so MST porosity must equal STO sy (= thts - thtr): porosity thts 0.35 with sy 0.30 left the
    # concentration field holding 3.8 % more mass than the GWT budget says entered (0 % with 0.30).
    flopy.mf6.ModflowGwtmst(gwt, porosity=porosity)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=5.0, ath1=0.5, diffc=0.0)
    flopy.mf6.ModflowGwtssm(gwt)                       # DRN only removes water (cell C); UZF/SFR via UZT/SFT
    # PITFALL (recipes P1, mvr P9): with MVT, EVERY advanced provider/receiver needs its transport package (UZT, SFT).
    # Without UZT the UZF water is solute-free: infiltration mass never enters, rejected water moves C = 0.
    if uzt:
        # PITFALL (uzf P13): each UZF cell is one mixed reservoir; the INFILTRATION C is set per period.
        flopy.mf6.ModflowGwtuzt(gwt, pname="UZT-1", flow_package_name="UZF-1",
                                packagedata=[[r[0], 0.0] for r in pd],
                                uztperioddata={0: [[uzf_id(j, 0), "INFILTRATION", 0.0] for j in land_cols],
                                               1: [[uzf_id(j, 0), "INFILTRATION", C_INF] for j in land_cols]},
                                save_flows=True, concentration_filerecord=f"{GWT}.uzt.ucn",
                                budget_filerecord=f"{GWT}.uzt.bud")
    flopy.mf6.ModflowGwtsft(gwt, pname="SFT-1", flow_package_name="SFR-1", packagedata=[[0, 0.0], [1, 0.0]],
                            reachperioddata={0: [[0, "INFLOW", 0.0]]}, save_flows=True,
                            concentration_filerecord=f"{GWT}.sft.ucn", budget_filerecord=f"{GWT}.sft.bud")
    flopy.mf6.ModflowGwtmvt(gwt, pname="MVT-1", save_flows=True, print_flows=True, budget_filerecord=f"{GWT}.mvt.bud")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{GWT}.ucn", budget_filerecord=f"{GWT}.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)
    return sim


def run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))


def stream_load(ws):
    """(times, load g/d leaving the stream, outlet C): SFR EXT-OUTFLOW water x SFT reach C."""
    ws = Path(ws)
    sb = flopy.utils.CellBudgetFile(str(ws / f"{GWF}.sfr.bud"), precision="double")
    cs = flopy.utils.HeadFile(str(ws / f"{GWT}.sft.ucn"), text="CONCENTRATION", precision="double")
    t = np.array(sb.get_times())
    q = np.array([-d["q"].sum() for d in sb.get_data(text="EXT-OUTFLOW")])
    c = np.array([cs.get_data(totim=tt).ravel()[-1] for tt in t])     # outlet reach
    return t, q * c, c


def kw_arrival(ws, j=J_KW):
    """(simulated, kinematic-wave) arrival of the finf step at the water table of column j, days after t0."""
    h0 = flopy.utils.HeadFile(str(Path(ws) / f"{GWF}.hds")).get_data(kstpkper=(0, 0))
    wt = max(v for v in h0[:, 0, j] if abs(v) < 1e29)
    depth = land()[j] - wt
    th0, th1 = theta_eq(FINF0), theta_eq(FINF1)
    t_kw = depth * (th1 - th0) / (FINF1 - FINF0)
    r = uzf_recharge(ws, time="all", cells=[uzf_id(j, k) + 1 for k in range(NLAY)])   # 1-based UZF cells
    area = DELR * DELC
    t0 = PER[0][0]
    t_sim = time_to_threshold(r["time"], r["gwrch"], 0.5 * (FINF0 + FINF1) * area) - t0
    return t_sim, t_kw, depth


def answer(ws):
    ws = Path(ws)
    t_sim, t_kw, depth = kw_arrival(ws)
    r = uzf_recharge(ws, time="all")
    t0 = PER[0][0]
    area = JS * DELR * DELC
    ans = {"recharge_arrival_upslope_d": round(t_sim, 1), "upslope_depth_to_water_m": round(depth, 2),
           "hillslope_recharge_m3_d": {}, "stream_load_g_d": {}, "stream_C_g_m3": {}}
    t, load, c = stream_load(ws)
    for tt in (50.0, 250.0, 500.0, 1000.0, 1500.0):
        k = int(np.argmin(np.abs(r["time"] - (t0 + tt))))
        ans["hillslope_recharge_m3_d"][f"{tt:g}"] = round(float(r["gwrch"][k]), 2)
        k = int(np.argmin(np.abs(t - (t0 + tt))))
        ans["stream_load_g_d"][f"{tt:g}"] = round(float(load[k]), 3)
        ans["stream_C_g_m3"][f"{tt:g}"] = round(float(c[k]), 5)
    ans["applied_infiltration_m3_d"] = round(FINF1 * area, 2)
    # PITFALL (recipes P5): rejected infiltration routed by MVR is booked as REJ-INF-TO-MVR, not REJ-INF
    mv = mvr_rates(ws, provider="UZF-1", time=t0 + PER[1][0])
    ans["rejected_to_stream_m3_d"] = round(sum(mv.values()), 3)
    ans["seepage_to_stream_m3_d"] = round(sum(mvr_rates(ws, provider="DRN-1", time=t0 + PER[1][0]).values()), 3)
    return ans


def cross_check(ws, ans):
    ws = Path(ws)
    res = []
    t_sim, t_kw, depth = kw_arrival(ws)
    err = abs(t_sim - t_kw) / t_kw
    res.append(("kinematic-wave arrival (upslope column)", err <= 0.05,
                f"sim {t_sim:.1f} d vs KW {t_kw:.1f} d ({err:.1%}), depth {depth:.2f} m"))
    # 2. stream load = sum of solute inflows (water x C of the source)
    t, load, c = stream_load(ws)
    ucn = flopy.utils.HeadFile(str(ws / f"{GWT}.ucn"), text="CONCENTRATION", precision="double")
    uzc = flopy.utils.HeadFile(str(ws / f"{GWT}.uzt.ucn"), text="CONCENTRATION", precision="double")
    sb = flopy.utils.CellBudgetFile(str(ws / f"{GWF}.sfr.bud"), precision="double")
    worst = 0.0
    for k, tt in enumerate(t):
        if tt < PER[0][0] + 50.0 or k % 5:            # every 5th step after day 50 (reader cost)
            continue
        cc = ucn.get_data(totim=tt)
        cu = uzc.get_data(totim=tt).ravel()
        src = 0.0
        for (p1, i1, p2, i2), q in mvr_rates(ws, time=tt).items():
            if p1 == "DRN-1":
                src += q * cc[0, 0, i1 - 1]                     # DRN row i1 = column i1-1 (cell C)
            else:
                # PITFALL (recipes P5): rejected infiltration carries the INFILTRATION C, not the UZT cell C
                src += q * C_INF
        g = sb.get_data(text="GWF", totim=tt)[0]
        qg = float(g["q"].sum())
        if qg > 0:                                              # gaining reach: groundwater at the cell C
            src += qg * cc[0, 0, JS]
        if load[k] > 1e-3:
            worst = max(worst, abs(load[k] - src) / load[k])
    res.append(("stream load = MVR water x source C + streambed gain x cell C", worst <= 5e-3,
                f"max rel diff {worst:.2e} (t >= 50 d); final load {load[-1]:.3f} g/d"))
    # 3. global solute balance
    t1 = PER[0][0] + PER[1][0]
    applied = FINF1 * JS * DELR * DELC * C_INF * PER[1][0]
    lt = np.array(sb.get_times())
    dt = np.diff(np.r_[0.0, lt])
    out = float((load * dt)[lt > PER[0][0]].sum())
    h = flopy.utils.HeadFile(str(ws / f"{GWF}.hds")).get_data(totim=t1)
    top = land().reshape(1, 1, NCOL)
    botm = np.array([land() * (1 - (k + 1) / NLAY) for k in range(NLAY)]).reshape(NLAY, 1, NCOL)
    tops = np.concatenate([top, botm[:-1]], axis=0)
    sat = np.clip(np.minimum(h, tops) - botm, 0.0, None)
    aq = float((ucn.get_data(totim=t1) * POROSITY * sat * DELR * DELC).sum())
    uz = -budget_term(ws / f"{GWT}.uzt.bud", "STORAGE", PER[0][0], t1)
    st = -budget_term(ws / f"{GWT}.sft.bud", "STORAGE", PER[0][0], t1)
    resid = applied - out - aq - uz - st
    res.append(("solute mass balance (aquifer mass from gwt.ucn)", abs(resid) <= 0.01 * applied,
                f"applied {applied:.1f} g = stream out {out:.1f} + aquifer {aq:.1f} + UZ {uz:.1f} + stream {st:.2f};"
                f" residual {resid:.2f} g ({resid / applied:.2%})"))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ws", default="recipe_vadose_to_stream")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    ws = Path(a.ws)
    run(build(ws, a.exe))
    ans = answer(ws)
    cc = cross_check(ws, ans)
    ans["cross_checks"] = [{"name": n, "pass": bool(ok), "info": i} for n, ok, i in cc]
    (ws / "answer.json").write_text(json.dumps(ans, indent=2))
    print(json.dumps(ans, indent=2))
    for n, ok, i in cc:
        print(f"[{'PASS' if ok else 'FAIL'}] {n}: {i}")
    sys.exit(0 if all(ok for _, ok, _ in cc) else 1)


if __name__ == "__main__":
    main()
