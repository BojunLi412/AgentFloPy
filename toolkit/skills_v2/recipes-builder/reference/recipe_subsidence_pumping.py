"""Recipe: land subsidence from seasonal pumping (GWF + CSUB with no-delay and delay interbeds + WEL, seasonal
stress periods), four years.
Verified on MF6 6.8.1 / flopy 3.11.0. Copy and edit; do not import (the selftest does).

Problem: aquifer / clay aquitard / aquifer (csub-builder geometry). A well in the lower aquifer pumps
4000 m3/d in summer (180 d) and 1000 m3/d in winter (185.25 d) for four years. The aquitard has no-delay
interbeds; the lower aquifer has delay interbeds (4 m clay beds, 3 per cell). Answers: land subsidence over
time at the well and 1 km away, and its permanent (inelastic) part.

Two simulations in WS:
  WS/seasonal   the answer (8 seasonal stress periods after a steady period)
  WS/limit      the same model with the MEAN rate pumped without seasons (monotonic drawdown): the delay bed at
                the well is then a Terzaghi problem (cross-check 1)

Combines: gwf-builder (WEL sign P6, transient P3), csub-builder (HEAD_BASED P1/P2, ssv before sse P4, STO
ss = 0 P19, steady first period P16, delay bed thick = ONE bed P9, ndelaycells / first-step Tv P11, IMS
P18/P20, z-displacement P17). Combination pitfalls: recipes SKILL.md P12, P13.

Cross-checks (written to answer.json, exit code 1 if one fails):
  1. Terzaghi (limit run): compaction of the delay bed at the well (interbed-compaction OBS) vs Terzaghi
     superposed over the simulated head history of its cell (HEAD_BASED is linear while the head only falls),
     RMSE <= 2 % of the final compaction
  2. pumping schedule: pumped volume per season from the GWF budget = the planned rates x season length (<= 1e-6):
     catches a missing winter WEL block (stress-period data persist, recipes P12)
  3. subsidence = compacted volume: sum(cell area x compaction) = CSUB skeletal storage volume (budget), and
     the z-displacement of layer 1 = the column sum of compaction at the well, <= 0.5 %
Check: python skills_v2/tools/check_all.py WS/seasonal --pass csub:--stress-path
       python skills_v2/tools/check_all.py WS/limit --pass "csub:--stress-path --terzaghi 1e-5 1e-3 4 3 2.567 --icsub 794"

Units: m, d; Ss 1/m; kv m/d (csub P15); compaction and subsidence + = down. Run: python recipe_subsidence_pumping.py --ws WS --exe MF6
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
from mf6_read import (budget_term, csub_compaction, csub_storage, interbed_compaction,  # noqa: E402
                      land_subsidence, terzaghi_compaction)

# ---------------------------------------------------------------- inputs (m, d)
TOP, BOTM = -100.0, [-150.0, -170.0, -230.0]   # aquifer 50 m / clay aquitard 20 m / aquifer 60 m
KH = [10.0, 0.01, 15.0]
CG_SKE = 1.0e-5                                # coarse-grained Ss (HEAD_BASED: constant), 1/m
CG_THETA = 0.3
# interbeds: (layer, cdelay, thick m (ONE bed for delay), rnb, ssv, sse, theta, kv m/d)
BEDS = [(1, "nodelay", 16.0, 1.0, 5.0e-4, 5.0e-6, 0.45, 0.0),
        (2, "delay", 4.0, 3.0, 1.0e-3, 1.0e-5, 0.45, 1.0e-5)]          # cv = kv/ssv = 0.01 m2/d, Tv(1 yr) 0.91
NDELAY = 19                                    # csub P11
Q_SUMMER, Q_WINTER = -4000.0, -1000.0          # m3/d; NEGATIVE = pumping (gwf P6)
SUMMER, WINTER, NYEARS = 180.0, 185.25, 4
NSTP, TSMULT = 20, 1.2                         # per season: first step ~1 d, Tv 0.0025 (csub P11)
OBS_XY = (1000.0, 0.0)                         # offset of the second subsidence point from the well, m
SIM, GWF, CSUB = "sim", "gwf", "CSUB-1"
# limit: the delay bed at the well (interbed 794, 1-based) after its final drawdown of 2.567 m (step Terzaghi)
CHECK_ALL_ARGS = {"seasonal": ["--pass", "csub:--stress-path"],
                  "limit": ["--pass", "csub:--stress-path --terzaghi 1e-5 1e-3 4 3 2.567 --icsub 794"]}


def graded(d0=25.0, ncore=5, grow=1.4, nout=10):
    out = [d0 * grow**k for k in range(1, nout + 1)]
    return np.array(out[::-1] + [d0] * ncore + out)            # 25 cells, ~4.6 km each side


def ib_well_index():
    """0-based icsubno of the delay bed in the well cell (no-delay beds of layer 2 come first)."""
    n = graded().size
    c = n // 2
    return (n - 2) ** 2 + (c - 1) * (n - 2) + (c - 1)


def schedule(seasonal=True, winter_blocks=True):
    """[(perlen, nstp, tsmult)] and {kper: WEL rate or None (no block written)} after the steady period."""
    per, rates = [(1.0, 1, 1.0)], {0: 0.0}
    qmean = (Q_SUMMER * SUMMER + Q_WINTER * WINTER) / (SUMMER + WINTER)
    if not seasonal:
        per.append((NYEARS * (SUMMER + WINTER), 8 * NSTP, 1.03))
        rates[1] = qmean
        return per, rates
    for _ in range(NYEARS):
        for length, q in ((SUMMER, Q_SUMMER), (WINTER, Q_WINTER)):
            rates[len(per)] = q if (winter_blocks or q == Q_SUMMER) else None
            per.append((length, NSTP, TSMULT))
    return per, rates


def build(ws, exe, seasonal=True, winter_blocks=True, nstp=None):
    """winter_blocks=False / nstp exist only for the selftest negative controls (recipes P12, P13)."""
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    per, rates = schedule(seasonal, winter_blocks)
    if nstp:
        per = [per[0]] + [(p[0], nstp, 1.0) for p in per[1:]]
    # csub P16: steady first period (initial stresses from it)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(per), perioddata=per)
    # csub P18/P20: outer_dvclose 1e-6 + a strict rclose (not 1e-8: delay-bed heads stall)
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", linear_acceleration="BICGSTAB", outer_maximum=200,
                               inner_maximum=500, outer_dvclose=1e-6, inner_dvclose=1e-8, rcloserecord=[1e-4, "strict"])
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    sim.register_ims_package(ims, [GWF])
    d = graded()
    n = d.size
    c = n // 2
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=n, ncol=n, delr=d, delc=d, top=TOP, botm=BOTM, length_units="METERS")
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=np.array(KH)[:, None, None] * np.ones((3, n, n)),
                            save_specific_discharge=True)
    # csub P19: STO ss = 0 with CSUB (CSUB holds the skeletal and water storage)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, sy=0.0, steady_state={0: True},
                            transient={k: True for k in range(1, len(per))})
    edge = sorted({(L, i, j) for L in range(3) for i in range(n) for j in (0, n - 1)} |
                  {(L, i, j) for L in range(3) for j in range(n) for i in (0, n - 1)})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[e, 0.0] for e in edge], pname="CHD-1")
    # PITFALL (recipes P12): stress-period data PERSIST. A season with no WEL block keeps the previous season's rate:
    # write a block for EVERY season (also the low or zero ones).
    spd = {k: [[(2, c, c), q]] for k, q in rates.items() if q is not None}
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=spd, pname="WEL-1")
    # ---------------------------------------------------------- CSUB (csub-builder template, HEAD_BASED)
    pk = []
    for L, cd, th, rnb, ssv, sse, tht, kv in BEDS:
        for i in range(1, n - 1):                        # csub P13: no interbeds in CHD cells
            for j in range(1, n - 1):
                # csub P4: ssv (inelastic) BEFORE sse; P9: delay thick = ONE bed, rnb = number of beds;
                # P1/P10: pcs0 and h0 are offsets (0 = normally consolidated, same head as the aquifer).
                pk.append((len(pk), (L, i, j), cd, 0.0, th, rnb, ssv, sse, tht, kv, 0.0, f"ib{L + 1}"))
    obs = [("db_well", "interbed-compaction", (ib_well_index(),)),       # csub P17: flopy id 0-based
           ("comp_l3", "compaction-cell", (2, c, c))]
    flopy.mf6.ModflowGwfcsub(gwf, pname=CSUB, head_based=True, ndelaycells=NDELAY, boundnames=True,
                             ninterbeds=len(pk), packagedata=pk, cg_ske_cr=CG_SKE, cg_theta=CG_THETA,
                             sgm=1.7, sgs=2.0, gammaw=9806.65, beta=4.6512e-10, save_flows=True, print_input=False,
                             compaction_filerecord=f"{GWF}.csub.cmp", compaction_interbed_filerecord=f"{GWF}.csub.cmpi",
                             compaction_coarse_filerecord=f"{GWF}.csub.cmpc",
                             compaction_inelastic_filerecord=f"{GWF}.csub.cmpv",
                             compaction_elastic_filerecord=f"{GWF}.csub.cmpe",
                             zdisplacement_filerecord=f"{GWF}.csub.zdis",
                             observations={f"{GWF}.csub.obs.csv": obs})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    assert pk[ib_well_index()][1] == (2, c, c) and pk[ib_well_index()][2] == "delay"
    return sim


def run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise SystemExit(f"MF6 failed in {sim.sim_path}:\n" + "\n".join(buff[-30:]))


def build_all(ws, exe, **kw):
    ws = Path(ws)
    run(build(ws / "seasonal", exe, **kw))
    run(build(ws / "limit", exe, seasonal=False))


def well_xy():
    d = graded()
    xc = np.cumsum(d) - d / 2
    c = d.size // 2
    return float(xc[c]), float(d.sum() - xc[c])                 # y from the south edge


def answer(ws):
    ws = Path(ws) / "seasonal"
    xw, yw = well_xy()
    ans = {"land_subsidence_at_well_m": {}, f"land_subsidence_{OBS_XY[0]:g}m_away_m": {}}
    t = 1.0
    per, _ = schedule()
    for k in range(1, len(per)):
        t += per[k][0]
        lab = f"y{(k - 1) // 2 + 1}_{'summer' if k % 2 else 'winter'}"
        ans["land_subsidence_at_well_m"][lab] = round(float(land_subsidence(ws, x=xw, y=yw, time=t)), 5)
        ans[f"land_subsidence_{OBS_XY[0]:g}m_away_m"][lab] = round(
            float(land_subsidence(ws, x=xw + OBS_XY[0], y=yw + OBS_XY[1], time=t)), 5)
    d = graded()
    c = d.size // 2
    inel = csub_compaction(ws, kind="inelastic")[:, c, c].sum()
    tot = csub_compaction(ws, kind="total")[:, c, c].sum()
    ans["inelastic_share_at_well"] = round(float(inel / tot), 4)
    ans["compaction_by_layer_at_well_m"] = {f"L{L + 1}": round(float(v), 5)
                                           for L, v in enumerate(csub_compaction(ws, kind="total")[:, c, c])}
    return ans


def cross_check(ws, ans):
    ws = Path(ws)
    res = []
    # 1. Terzaghi superposed over the head history (limit run, monotonic drawdown)
    lim = ws / "limit"
    t_obs, comp = interbed_compaction(lim, ib_well_index() + 1, time="all")     # 1-based interbed number
    hf = flopy.utils.HeadFile(str(lim / f"{GWF}.hds"))
    c = graded().size // 2
    th = np.array(hf.get_times())
    h = np.array([hf.get_data(totim=tt)[2, c, c] for tt in th])
    _, _, b, rnb, ssv, _, _, kv = BEDS[1]
    dh = -np.diff(np.r_[0.0, h])                        # head drop in each step (step change at its start)
    t_start = th - np.diff(np.r_[0.0, th])
    ana = np.array([sum(dh[k] * terzaghi_compaction(t - t_start[k], kv, ssv, b, rnb, 1.0)
                        for k in range(len(th)) if t_start[k] < t) for t in t_obs])
    rmse = float(np.sqrt(np.mean((comp - ana) ** 2)))
    res.append(("delay bed vs Terzaghi superposed on the head history (limit run)", rmse <= 0.02 * abs(comp[-1]),
                f"RMSE {rmse:.2e} m = {rmse / abs(comp[-1]):.2%} of the final {comp[-1]:.4f} m (Terzaghi {ana[-1]:.4f} m)"))
    # 2. pumping schedule: pumped volume per season = plan
    sea = ws / "seasonal"
    per, _ = schedule()
    t, worst = 1.0, 0.0
    for k in range(1, len(per)):
        q_plan = Q_SUMMER if k % 2 else Q_WINTER
        v = budget_term(sea / f"{GWF}.cbc", "WEL", t, t + per[k][0])
        worst = max(worst, abs(v - q_plan * per[k][0]) / abs(q_plan * per[k][0]))
        t += per[k][0]
    res.append(("pumped volume per season = planned schedule", worst <= 1e-6, f"max rel diff {worst:.1e}"))
    # 3. compaction = CSUB storage volume; z-displacement = column sum
    d = graded()
    area = np.outer(d, d)
    cmp_ = csub_compaction(sea, kind="total")
    vol = float((cmp_ * area[None]).sum())
    st = csub_storage(sea, t0=0.0, t1=t)["skeletal"]
    zd = csub_compaction(sea, kind="zdisplacement")[0, c, c]
    col = cmp_[:, c, c].sum()
    ok = abs(vol - st) <= 5e-3 * abs(st) and abs(zd - col) <= 5e-3 * abs(col)
    res.append(("compacted volume = CSUB storage; z-displacement = column compaction", ok,
                f"sum(area x compaction) {vol:.1f} vs skeletal storage {st:.1f} m3; zdis {zd:.5f} vs column {col:.5f} m"))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ws", default="recipe_subsidence")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    ws = Path(a.ws)
    build_all(ws, a.exe)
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
