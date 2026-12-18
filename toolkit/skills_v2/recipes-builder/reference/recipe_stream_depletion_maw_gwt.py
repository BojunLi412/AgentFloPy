"""Recipe: stream depletion by a multi-layer MAW well + solute from the stream (GWF + SFR + MAW + GWT + SFT + MWT).
Verified on MF6 6.8.1 / flopy 3.11.0. Copy and edit; do not import (the selftest does).

Problem: a stream (SFR, layer 1) carries a solute (C_IN = 50 mg/L). A well 100 m away, screened in the
upper and the lower aquifer of a 3-layer system (aquifer / aquitard / aquifer), starts pumping 1500 m3/d.
Answers: stream depletion fraction over time, and the concentration of the pumped water.

Combines: gwf-builder (aquifer, STO), sfr-builder (SFR, depletion P9, SFT P10/P15), maw-builder
(multi-layer MAW P1/P5/P11/P12), gwt-builder (GWT, P1/P3/P10/P11). Combination pitfalls: recipes SKILL.md P1, P5, P14.

Cross-checks (written to answer.json, exit code 1 if one fails):
  1. single-layer limit: the same recipe with one layer (same T, S) and a one-connection MAW vs Hunt (1999)
     stream depletion, max |error| <= 0.03 Q (sfr-builder P9; check_sfr --depletion needs a WEL, not a MAW)
  2. pumped C = MWT RATE mass rate / MAW RATE volume rate (budget files) vs the MWT concentration file
     (what mf6_read.pumped_concentration returns), every saved time, relative error <= 1e-4
  3. mixing: the MWT well C = sum(q_conn x C_cell) / sum(q_conn) over the connections (aquifer -> well)
     from maw_flows + gwt.ucn, every saved time with C > 1e-3, relative error <= 1e-3
Check: python skills_v2/tools/check_all.py WS --pass "gwt:--cmin 0 --cmax 50" --pass sfr:--manning

Units: m, d, m3/d, mg/L (= g/m3). Run:  python recipe_stream_depletion_maw_gwt.py --ws WS --exe MF6
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

import flopy
import numpy as np
from scipy.special import erfc, erfcx


def _tools() -> Path:
    """skills_v2/tools (mf6_read.py), found above this file or the working folder, or $MF6_READ_DIR."""
    env = os.environ.get("MF6_READ_DIR")
    cands = ([Path(env)] if env else []) + [p / "skills_v2" / "tools" for b in (Path(__file__).resolve(), Path.cwd())
                                            for p in (b, *b.parents)] + [Path(__file__).resolve().parents[2] / "tools"]
    for c in cands:
        if (c / "mf6_read.py").is_file():
            return c
    raise SystemExit("mf6_read.py not found: set MF6_READ_DIR=<repo>/skills_v2/tools")


sys.path.insert(0, str(_tools()))
from mf6_read import budget_term, maw_flows, pumped_concentration, sfr_leakage, value_at  # noqa: E402

# ---------------------------------------------------------------- inputs (m, d)
TOP, BOTM = 26.0, [16.0, 11.0, -4.0]          # aquifer 10 m / aquitard 5 m / aquifer 15 m
KH = [10.0, 0.05, 20.0]                        # m/d  -> T = 100 + 0.25 + 300 = 400.25 m2/d
SS = 5.0e-4                                    # 1/m  -> S = SS * 30 m = 0.015 (confined, linear)
POROSITY, ALPHA_L, ALPHA_T = 0.25, 5.0, 0.5
# stream (SFR in layer 1)
RTP, RWID, RBTH, RHK, RGRD, MANNING = 25.0, 10.0, 1.0, 0.5, 1.0e-3, 0.035   # lambda = RHK*RWID/RBTH = 5 m/d
Q_STREAM, C_IN = 20000.0, 50.0                 # m3/d INFLOW at the headwater reach, mg/L
# well (MAW, screened in layers 1 and 3)
Q_WELL, RW, DIST = -1500.0, 0.15, 100.0        # m3/d (NEGATIVE = pumping), radius m, stream-to-well m
SCREENS = [0, 2]
# time: steady pre-pumping period, then a year of pumping
PER = [(1.0, 1, 1.0), (365.0, 100, 1.05)]   # first pumping step 0.14 d (Hunt limit: 0.026 Q)
REPORT_T = [10.0, 30.0, 100.0, 365.0]          # days since pumping started
SIM, GWF, GWT = "sim", "gwf", "gwt"
CHECK_ALL_ARGS = ["--pass", f"gwt:--cmin 0 --cmax {C_IN:g}", "--pass", "sfr:--manning"]


def graded(d0=10.0, ncore=31, grow=1.25, nout=20):
    out = [d0 * grow**k for k in range(1, nout + 1)]
    return np.array(out[::-1] + [d0] * ncore + out)            # 71 cells, ~4.4 km each side


def well_ij():
    d = graded()
    jc = d.size // 2
    return jc, jc + int(round(DIST / d[jc]))


def manning_depth(q):
    return (q * MANNING / (86400.0 * RWID * math.sqrt(RGRD))) ** 0.6


def hunt(t, dist, T, S, lam):
    """Hunt (1999) depletion fraction (sfr-builder P9)."""
    t = np.asarray(t, float)
    u = np.sqrt(S * dist**2 / (4 * T * t))
    return erfc(u) - np.exp(-u**2) * erfcx(np.sqrt(lam**2 * t / (4 * S * T)) + u)


def build(ws, exe, single_layer=False, transport=True, mwt=True, sft=True):
    """single_layer: the Hunt limit (one layer, same T and S, one MAW connection, flow only).
    mwt / sft = False exist only for the selftest negative controls."""
    ws = Path(ws)
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(PER), perioddata=PER)
    # PITFALL (gwt P10): create the GWF IMS before the GWT IMS. One TDIS serves both models (recipes P14: never
    # give GWT its own time steps through FMI unless the flow is steady).
    ims = flopy.mf6.ModflowIms(sim, filename=f"{GWF}.ims", complexity="MODERATE", outer_maximum=200,
                               outer_dvclose=1e-6, inner_dvclose=1e-8, rcloserecord=[1e-3, "strict"],
                               linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    sim.register_ims_package(ims, [GWF])
    d = graded()
    n = d.size
    jc, jw = well_ij()
    if single_layer:
        nlay, botm = 1, [BOTM[-1]]
        k = sum(kh * (t - b) for kh, t, b in zip(KH, [TOP] + BOTM[:-1], BOTM)) / (TOP - BOTM[-1])
        k33 = k
    else:
        nlay, botm = 3, BOTM
        k = np.array(KH)[:, None, None] * np.ones((3, n, n))
        k33 = k
    dis = dict(nlay=nlay, nrow=n, ncol=n, delr=d, delc=d, top=TOP, botm=botm)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    stage0 = RTP + manning_depth(Q_STREAM)
    flopy.mf6.ModflowGwfic(gwf, strt=stage0)          # flat: no exchange before pumping
    # icelltype 0: linear (confined) so that the single-layer limit is the Hunt problem.
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k33, save_specific_discharge=True, save_saturation=True)
    # PITFALL (gwf P3 / sfr P9): a steady pre-pumping period gives the baseline leakage.
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=SS, sy=0.2, steady_state={0: True}, transient={1: True})

    # ---------------------------------------------------------- SFR (sfr-builder template "depletion")
    # PITFALL (sfr P2/P4/P1): rtp = channel bottom, rwid = channel width, time_conversion 86400.
    pkd = [[i, (0, i, jc), float(d[i]), RWID, RGRD, RTP, RBTH, RHK, MANNING, 1 if i in (0, n - 1) else 2, 1.0, 0]
           for i in range(n)]
    # PITFALL (sfr P11): + = upstream neighbour, - = downstream; headwater = reach 0 (never a -0).
    cd = [[i] + ([i - 1] if i > 0 else []) + ([-(i + 1)] if i < n - 1 else []) for i in range(n)]
    flopy.mf6.ModflowGwfsfr(gwf, pname="SFR-1", nreaches=n, packagedata=pkd, connectiondata=cd,
                            perioddata={0: [[0, "INFLOW", Q_STREAM]]}, time_conversion=86400.0,
                            length_conversion=1.0, save_flows=True, print_flows=True,
                            stage_filerecord=f"{GWF}.sfr.stg", budget_filerecord=f"{GWF}.sfr.cbc")

    # ---------------------------------------------------------- MAW (maw-builder template "multilayer")
    screens = [0] if single_layer else SCREENS
    # PITFALL (maw P3): RADIUS, not diameter. PITFALL (maw P5): MAW splits Q by conductance x (h_cell - h_w);
    # never split Q over WEL cells by T. PITFALL (maw P12): connection order is not the layer; read node2.
    conn = [(0, ic, (L, jc, jw), TOP if L == 0 else botm[L - 1], botm[L], 0.0, 0.0) for ic, L in enumerate(screens)]
    flopy.mf6.ModflowGwfmaw(gwf, pname="MAW-1", nmawwells=1,
                            packagedata=[(0, RW, botm[-1], stage0, "THIEM", len(conn))], connectiondata=conn,
                            perioddata={0: [(0, "rate", 0.0)], 1: [(0, "rate", Q_WELL)]},
                            save_flows=True, print_flows=True,
                            head_filerecord=f"{GWF}.maw.hds", budget_filerecord=f"{GWF}.maw.cbc")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    if not transport:
        return sim

    # ---------------------------------------------------------- GWT + SFT + MWT
    imt = flopy.mf6.ModflowIms(sim, filename=f"{GWT}.ims", complexity="MODERATE", outer_maximum=100,
                               outer_dvclose=1e-8, inner_dvclose=1e-10, linear_acceleration="BICGSTAB")
    gwt = flopy.mf6.ModflowGwt(sim, modelname=GWT, save_flows=True)
    sim.register_ims_package(imt, [GWT])
    flopy.mf6.ModflowGwtdis(gwt, **dis)                 # PITFALL (gwt P7): the SAME dis dict as GWF
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POROSITY)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")          # PITFALL (gwt P3)
    flopy.mf6.ModflowGwtdsp(gwt, alh=ALPHA_L, ath1=ALPHA_T, diffc=0.0)
    # SSM is required as soon as GWF has a boundary package (loud); SFR and MAW are carried by SFT / MWT,
    # so no SSM source is listed. PITFALL (recipes P1): an advanced flow package with no transport counterpart
    # exchanges water at C = 0 (SFR leakage) or carries the aquifer C through the bore (MAW cross-flow).
    flopy.mf6.ModflowGwtssm(gwt)
    if sft:
        # PITFALL (sfr P10/P15): flow_package_name = the SFR pname; INFLOW C per reach (unset = 0).
        flopy.mf6.ModflowGwtsft(gwt, pname="SFT-1", flow_package_name="SFR-1",
                                packagedata=[[i, C_IN] for i in range(n)], reachperioddata={0: [[0, "INFLOW", C_IN]]},
                                save_flows=True, print_flows=True,
                                concentration_filerecord=f"{GWT}.sft.ucn", budget_filerecord=f"{GWT}.sft.cbc")
    if mwt:
        # PITFALL (maw P11): a multi-layer MAW needs MWT: the well water is a mixture, and an SSM entry
        # would carry the aux C, not the mixed well C, through the bore.
        # PITFALL (recipes P5): the pumped C is the MWT well C (gwt.mwt.ucn), NOT the gwt.ucn value of a well cell.
        flopy.mf6.ModflowGwtmwt(gwt, pname="MWT-1", flow_package_name="MAW-1", packagedata=[[0, 0.0]],
                                save_flows=True, print_flows=True,
                                concentration_filerecord=f"{GWT}.mwt.ucn", budget_filerecord=f"{GWT}.mwt.cbc")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{GWT}.ucn", budget_filerecord=f"{GWT}.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)
    return sim


def run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))


def depletion(ws):
    """(t since pumping, depletion fraction): change of the net aquifer->stream leakage / |Q delivered|."""
    t, leak = sfr_leakage(ws, time="all", into="stream")
    t0 = PER[0][0]
    rate = maw_flows(ws, well=1, time="all")["rate"]
    m = t > t0 + 1e-9
    return t[m] - t0, (leak[~m][-1] - leak[m]) / np.abs(rate[m])


def answer(ws):
    ws = Path(ws)
    tp, dep = depletion(ws)
    t0 = PER[0][0]
    ans = {"depletion_fraction": {}, "pumped_C_mg_L": {}}
    for t in REPORT_T:
        k = int(np.argmin(np.abs(tp - t)))
        ans["depletion_fraction"][f"{tp[k]:.1f}"] = round(float(dep[k]), 4)
        ans["pumped_C_mg_L"][f"{tp[k]:.1f}"] = round(pumped_concentration(ws, package="MAW-1", time=t0 + tp[k]), 4)
    f = maw_flows(ws, well=1)
    lay = [c[0] + 1 for c in f["cellid"]]
    ans["inflow_by_layer_m3_d"] = {f"L{L}": round(float(q), 2) for L, q in zip(lay, f["q_conn"])}
    # PITFALL (recipes P5): the well-cell C of layer 1 is not the pumped C
    mg = flopy.mf6.utils.MfGrdFile(str(ws / f"{GWF}.dis.grb")).modelgrid
    i, j = well_ij()
    x_w, y_w = float(mg.xcellcenters[i, j]), float(mg.ycellcenters[i, j])
    ans["cell_C_layer1_at_well_mg_L"] = round(value_at(ws / f"{GWT}.ucn", ws / f"{GWF}.dis.grb", x_w, y_w,
                                                       text="CONCENTRATION", layer=0), 4)
    return ans


def cross_check(ws, ans, exe):
    ws = Path(ws)
    res = []
    # 1. single-layer limit vs Hunt
    wl = ws / "limit_single_layer"
    run(build(wl, exe, single_layer=True, transport=False))
    tp, dep = depletion(wl)
    T = sum(kh * (t - b) for kh, t, b in zip(KH, [TOP] + BOTM[:-1], BOTM))
    S = SS * (TOP - BOTM[-1])
    m = tp >= 1.0
    ana = hunt(tp[m], DIST, T, S, RHK * RWID / RBTH)
    err = np.abs(dep[m] - ana)
    res.append(("single-layer limit vs Hunt (1999)", bool(err.max() <= 0.03),
                f"max |err| {err.max():.4f} Q (t >= 1 d); at 365 d sim {dep[-1]:.4f} vs Hunt {ana[-1]:.4f}"))
    # 2. pumped C = mass rate / volume rate
    tm, cm = [], []
    mwt_bud, maw_bud = ws / f"{GWT}.mwt.cbc", ws / f"{GWF}.maw.cbc"
    times = flopy.utils.CellBudgetFile(str(mwt_bud), precision="double").get_times()
    worst = 0.0
    for t in times:
        if t <= PER[0][0]:
            continue
        mass = budget_term(mwt_bud, "RATE", t0=t)          # g/d, + = into the well
        vol = budget_term(maw_bud, "RATE", t0=t)            # m3/d, + = into the well
        c_ratio = mass / vol
        c_file = pumped_concentration(ws, package="MAW-1", time=t)
        if c_file > 1e-6:
            worst = max(worst, abs(c_ratio - c_file) / c_file)
        tm.append(t)
        cm.append(c_ratio)
    res.append(("pumped C = MWT mass rate / MAW volume rate", worst <= 1e-4,
                f"max rel diff {worst:.2e}; final {cm[-1]:.4f} mg/L"))
    # 3. mixing: MWT well C = inflow-weighted C of the aquifer cells the connections draw from
    #    (independent of MWT: MAW connection flows x gwt.ucn cell values; bore storage is negligible)
    ucn = flopy.utils.HeadFile(str(ws / f"{GWT}.ucn"), text="CONCENTRATION", precision="double")
    worst, last = 0.0, None
    for t in ucn.get_times()[1:]:
        f = maw_flows(ws, well=1, time=t)
        c = ucn.get_data(totim=t)
        cin = np.array([c[cid] for cid in f["cellid"]])
        q = np.asarray(f["q_conn"])
        if (q < 0).any():                 # cross-flow out of the well: the simple mix does not apply
            continue
        cmix = float((q * cin).sum() / q.sum())
        cw = pumped_concentration(ws, package="MAW-1", time=t)
        if cw > 1e-3:
            worst = max(worst, abs(cmix - cw) / cw)
        last = (cmix, cw)
    res.append(("MWT well C = inflow-weighted cell C (mixing)", worst <= 1e-3,
                f"max rel diff {worst:.2e} (C > 1e-3); final mix {last[0]:.4f} vs MWT {last[1]:.4f} mg/L"))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ws", default="recipe_stream_depletion")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    ws = Path(a.ws)
    run(build(ws, a.exe))
    ans = answer(ws)
    cc = cross_check(ws, ans, a.exe)
    ans["cross_checks"] = [{"name": n, "pass": ok, "info": i} for n, ok, i in cc]
    (ws / "answer.json").write_text(json.dumps(ans, indent=2))
    print(json.dumps(ans, indent=2))
    for n, ok, i in cc:
        print(f"[{'PASS' if ok else 'FAIL'}] {n}: {i}")
    sys.exit(0 if all(ok for _, ok, _ in cc) else 1)


if __name__ == "__main__":
    main()
