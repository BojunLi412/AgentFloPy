"""Recipe: lake + stream network with recharge (GWF + LAK + SFR + MVR + RCH), wet and dry season.
Verified on MF6 6.8.1 / flopy 3.11.0. Copy and edit; do not import (the selftest does).

Problem: a tributary (SFR) flows into a lake (LAK) through MVR; the lake spills over a weir into the main
stream (LAK outlet -> MVR -> SFR); a gauge sits 12 reaches down the main stream. The aquifer gets seasonal
recharge (not under the lake: the lake gets RAINFALL instead) and drains to the streams, the lake and a
fixed-head valley boundary (CHD, east edge). Steady spin-up, then a 120-day wet and a 245-day dry season.
Answers: lake stage, lake outlet flow and gauge flow (per season and at the end).

Combines: gwf-builder (aquifer, RCH, CHD, STO), lak-builder (LAK on top, outlet P11, stage P8, solver P16),
sfr-builder (two chains in one SFR package, P1/P2/P5/P7), mvr-builder (SFR -> LAK and LAK outlet -> SFR,
P11/P12/P15). Combination pitfalls: recipes SKILL.md P3, P4, P5, P16.

Cross-checks (written to answer.json, exit code 1 if one fails):
  1. network water balance over the transient run: tributary inflow + lake rainfall + groundwater discharge
     into streams and lake - evaporation - outflow at the stream outlet - lake storage gain = 0, with the lake
     storage gain from the STAGE file (A x d(stage)), not from the LAK budget; |residual| <= 1e-5 of the inflow
  2. movers: water leaving the providers (SFR TO-MVR, LAK TO-MVR) = water arriving (LAK / SFR FROM-MVR),
     and the lake outlet flow (LAK TO-MVR) = the main-stem headwater FROM-MVR, every saved step (<= 1e-6)
  3. gauge flow = outlet flow + main-stem reach gains up to the gauge (SFR budget, per reach), last step
Check: python skills_v2/tools/check_all.py WS --pass "lak:--expect transient"

Units: m, d, m3/d; rainfall/evaporation/recharge m/d. Run: python recipe_lake_stream_network.py --ws WS --exe MF6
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
from mf6_read import budget_term, lak_stage, mvr_rates, sfr_flow  # noqa: E402

# ---------------------------------------------------------------- inputs (m, d)
N, D = 25, 100.0                               # 25 x 25 cells of 100 m, 1 layer
TOP, BOT, K, SS = 30.0, 0.0, 5.0, 1.0e-4       # confined (icelltype 0) for a linear, robust example
H_CHD = 12.0                                   # valley boundary, east column
# lake (on top of the aquifer: VERTICAL connections to the lowered cells)
LAKE_CELLS = [(i, j) for i in (7, 8, 9) for j in (5, 6, 7)]       # 9 cells = 90 000 m2
LAKE_BOT, LAKE_STRT, BEDLEAK = 16.0, 18.2, 0.1                    # m, m (ELEVATION), 1/d
WEIR_INV, WEIR_W = 18.0, 5.0
# streams: tributary N -> S in column 6 (rows 0-5) into the lake; main stem from the lake E along row 8
TRIB = [(i, 6) for i in range(0, 6)]
MAIN = [(8, j) for j in range(8, N - 1)]       # 16 reaches, the last next to the CHD column
RTP_TRIB = list(np.linspace(20.0, 18.5, len(TRIB)))
RTP_MAIN = list(np.linspace(17.5, 12.5, len(MAIN)))
RWID, RBTH, RHK, RGRD, MANNING = 5.0, 1.0, 0.5, 1.0e-3, 0.035
GAUGE = len(TRIB) + 12                          # 1-based reach number of the gauge (main-stem reach 12)
# seasons: (name, perlen, nstp, trib inflow m3/d, rainfall m/d, evaporation m/d, recharge m/d)
SEASONS = [("spinup", 1.0, 1, 1500.0, 0.0012, 0.0035, 0.0005),
           ("wet", 120.0, 24, 3000.0, 0.003, 0.002, 0.001),
           ("dry", 245.0, 49, 1200.0, 0.0005, 0.004, 0.0002)]
SIM, GWF = "sim", "gwf"
CHECK_ALL_ARGS = ["--pass", "lak:--expect transient"]


def lake_area():
    return len(LAKE_CELLS) * D * D


def build(ws, exe, rain_as_rch=False, outer_maximum=500, inflow_main=0.0):
    """rain_as_rch / outer_maximum / inflow_main exist only for the selftest negative controls."""
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(SEASONS),
                          perioddata=[(s[1], s[2], 1.0) for s in SEASONS])
    # PITFALL (recipes P16, lak P16, mvr P15): the solver must suit the most demanding package: LAK converges
    # linearly (hundreds of outer iterations) and MVR needs >= 2. The SFR template's IMS (MODERATE,
    # outer_maximum 100) is not enough for LAK + MVR.
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_maximum=outer_maximum, outer_dvclose=1e-6,
                               inner_dvclose=1e-8, linear_acceleration="BICGSTAB", filename=f"{GWF}.ims")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    sim.register_ims_package(ims, [GWF])
    top = np.full((N, N), TOP)
    for i, j in LAKE_CELLS:
        top[i, j] = LAKE_BOT                     # lake bottom = top of the cells below it (lak vertical mode)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=N, ncol=N, delr=D, delc=D, top=top, botm=BOT)
    flopy.mf6.ModflowGwfic(gwf, strt=16.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=SS, sy=0.2, steady_state={0: True},
                            transient={k: True for k in range(1, len(SEASONS))})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, N - 1), H_CHD] for i in range(N)], pname="CHD-1")
    # PITFALL (recipes P3): rain on the lake is LAK RAINFALL. MF6 6.8.1 silently DROPS recharge (array or list RCH)
    # in cells under a VERTICAL lake connection (tested: RCH 2955 of 3000 m3/d applied), so "rain on the
    # lake as RCH" gives the lake no rain at all. Keep RCH off the lake cells and say why.
    rch = {}
    for k, s in enumerate(SEASONS):
        a = np.full((N, N), s[6])
        for i, j in LAKE_CELLS:
            a[i, j] = s[4] if rain_as_rch else 0.0
        rch[k] = a
    flopy.mf6.ModflowGwfrcha(gwf, pname="RCH-1", recharge=rch)

    # ---------------------------------------------------------- SFR: two chains in one package
    reaches = TRIB + MAIN
    nt = len(TRIB)
    conn = {r: [] for r in range(len(reaches))}
    for chain in (list(range(nt)), list(range(nt, len(reaches)))):
        for a, b in zip(chain[:-1], chain[1:]):
            conn[a].append(-b)                   # sfr P11: - = downstream
            conn[b].append(a)
    rtp = RTP_TRIB + RTP_MAIN
    pkd = [[r, (0, *c), D, RWID, RGRD, rtp[r], RBTH, RHK, MANNING, len(conn[r]), 1.0, 0]
           for r, c in enumerate(reaches)]
    # PITFALL (sfr P5, recipes P4): INFLOW only on the tributary headwater. The main stem is fed by the lake
    # outlet through MVR; an INFLOW left on its first reach (the mvr template's sfr_package default)
    # adds water that comes from nowhere, and the network balance still closes.
    per = {}
    for k, s in enumerate(SEASONS):
        per[k] = [[0, "INFLOW", s[3]]] + ([[nt, "INFLOW", inflow_main]] if inflow_main else [])
    flopy.mf6.ModflowGwfsfr(gwf, pname="SFR-1", nreaches=len(reaches), packagedata=pkd,
                            connectiondata=[[r] + conn[r] for r in range(len(reaches))], perioddata=per,
                            time_conversion=86400.0, length_conversion=1.0,   # sfr P1
                            mover=True, save_flows=True, print_flows=True,   # mvr P11: mover on both ends
                            stage_filerecord=f"{GWF}.sfr.stg", budget_filerecord=f"{GWF}.sfr.bud")

    # ---------------------------------------------------------- LAK with a weir outlet
    lconn = [[0, n, (0, i, j), "VERTICAL", BEDLEAK, 0.0, 0.0, 0.0, 0.0] for n, (i, j) in enumerate(LAKE_CELLS)]
    lper = {k: [[0, "rainfall", 0.0 if rain_as_rch else s[4]], [0, "evaporation", s[5]]] for k, s in enumerate(SEASONS)}
    # PITFALL (lak P11): outlets need time_conversion 86400; lakeout -1 = leaves the model unless MVR takes it.
    # PITFALL (lak P5): strt is an ELEVATION. PITFALL (lak P7): rainfall / evaporation in m/d.
    flopy.mf6.ModflowGwflak(gwf, pname="LAK-1", nlakes=1, noutlets=1, time_conversion=86400.0,
                            packagedata=[[0, LAKE_STRT, len(lconn)]], connectiondata=lconn,
                            outlets=[[0, 0, -1, "WEIR", WEIR_INV, WEIR_W, 0.0, 0.0]], perioddata=lper,
                            mover=True, save_flows=True, print_flows=True,
                            stage_filerecord=f"{GWF}.lak.stg", budget_filerecord=f"{GWF}.lak.bud")

    # ---------------------------------------------------------- MVR
    # PITFALL (mvr P12): pnames exactly as in the name file. Provider ids: SFR reach, LAK OUTLET;
    # receiver ids: LAK LAKE, SFR reach (0-based here, flopy adds 1). PITFALL (mvr P3): one period block
    # persists, so the movers below apply to every season.
    flopy.mf6.ModflowGwfmvr(gwf, pname="MVR-1", maxmvr=2, maxpackages=2, packages=[["SFR-1"], ["LAK-1"]],
                            perioddata={0: [("SFR-1", nt - 1, "LAK-1", 0, "FACTOR", 1.0),
                                            ("LAK-1", 0, "SFR-1", nt, "FACTOR", 1.0)]},
                            print_flows=True, budget_filerecord=f"{GWF}.mvr.bud")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    return sim


def run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))


def season_ends():
    ends, t = [], 0.0
    for s in SEASONS:
        t += s[1]
        ends.append((s[0], t))
    return ends


def answer(ws):
    ws = Path(ws)
    ans = {"lake_stage_m": {}, "lake_outlet_flow_m3_d": {}, "gauge_flow_m3_d": {}}
    for name, t in season_ends():
        ans["lake_stage_m"][name] = round(float(lak_stage(ws, lake=1, time=t)), 4)
        # PITFALL (recipes P5, mvr P7): the outlet flow is booked as LAK TO-MVR (moved), not EXT-OUTFLOW.
        ans["lake_outlet_flow_m3_d"][name] = round(sum(mvr_rates(ws, provider="LAK-1", time=t).values()), 2)
        # PITFALL (sfr P7): sfr_flow is positive; OBS downstream-flow is negative.
        ans["gauge_flow_m3_d"][name] = round(float(sfr_flow(ws, reach=GAUGE, time=t)), 2)
    t, st = lak_stage(ws, lake=1, time="all")
    ans["lake_stage_range_m"] = [round(float(np.nanmin(st)), 4), round(float(np.nanmax(st)), 4)]
    return ans


def cross_check(ws, ans):
    ws = Path(ws)
    sfr, lak = ws / f"{GWF}.sfr.bud", ws / f"{GWF}.lak.bud"
    t0, t1 = SEASONS[0][1], season_ends()[-1][1]
    res = []
    # 1. network balance over [t0, t1] (package files: + = into the stream / lake)
    v = {k: budget_term(sfr, k, t0, t1) for k in ("EXT-INFLOW", "GWF", "EXT-OUTFLOW", "TO-MVR", "FROM-MVR")}
    w = {k: budget_term(lak, k, t0, t1) for k in ("RAINFALL", "EVAPORATION", "GWF", "EXT-OUTFLOW", "TO-MVR",
                                                 "FROM-MVR")}
    dv = lake_area() * (lak_stage(ws, 1, time=t1) - lak_stage(ws, 1, time=t0))     # from the STAGE file
    inflow = v["EXT-INFLOW"] + w["RAINFALL"] + max(v["GWF"], 0) + max(w["GWF"], 0)
    resid = (v["EXT-INFLOW"] + w["RAINFALL"] + w["EVAPORATION"] + v["GWF"] + w["GWF"] + v["EXT-OUTFLOW"]
             + w["EXT-OUTFLOW"] - dv)
    res.append(("network water balance (stage-file storage)", abs(resid) <= 1e-5 * inflow,
                f"residual {resid:.3f} m3 of {inflow:.1f} m3 in ({abs(resid) / inflow:.1e}); tributary "
                f"{v['EXT-INFLOW']:.0f}, rain {w['RAINFALL']:.0f}, evap {-w['EVAPORATION']:.0f}, groundwater "
                f"{v['GWF'] + w['GWF']:.0f}, outlet {-v['EXT-OUTFLOW']:.0f}, lake dV {dv:.0f} m3"))
    # 2. movers balance, every step
    worst = 0.0
    times = flopy.utils.CellBudgetFile(str(sfr), precision="double").get_times()
    for t in times:
        out_ = -(budget_term(sfr, "TO-MVR", t) + budget_term(lak, "TO-MVR", t))
        in_ = budget_term(sfr, "FROM-MVR", t) + budget_term(lak, "FROM-MVR", t)
        outlet = sum(mvr_rates(ws, provider="LAK-1", time=t).values())
        worst = max(worst, abs(out_ - in_) / max(out_, 1.0), abs(outlet - budget_term(sfr, "FROM-MVR", t)) / max(outlet, 1.0))
    res.append(("movers: provided = received, outlet = main-stem FROM-MVR", worst <= 1e-6,
                f"max rel diff {worst:.1e} over {len(times)} steps"))
    # 3. gauge = outlet + gains of main-stem reaches 1..gauge (last step)
    cbc = flopy.utils.CellBudgetFile(str(sfr), precision="double")
    g = cbc.get_data(text="GWF")[-1]
    per = np.zeros(len(TRIB) + len(MAIN))
    np.add.at(per, np.asarray(g["node"]) - 1, g["q"])
    outlet = ans["lake_outlet_flow_m3_d"]["dry"]
    expect = outlet + per[len(TRIB):GAUGE].sum()
    gauge = sfr_flow(ws, reach=GAUGE)
    res.append(("gauge flow = outlet + main-stem gains", abs(gauge - expect) <= 1e-4 * max(gauge, 1.0) + 0.01,
                f"gauge {gauge:.3f} vs {expect:.3f} m3/d"))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ws", default="recipe_lake_stream")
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
