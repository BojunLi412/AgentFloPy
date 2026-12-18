"""Verified iterative-workflow template (MF6 6.8.1, flopy 3.11.0, scipy 1.18). Copy and edit.

Repeated MF6 runs driven from Python: optimisation by bisection, calibration by least squares,
finite-difference sensitivities. Helpers: ../tools_iterate.py (imported below). Units: m and DAYS.

Modes (see SKILL.md §1 Choose table):
  "drawdown"    max pumping Q of an UNCONFINED well so that the drawdown at a protected POINT
                (not a cell centre) stays <= S_LIM; bisection on Q; vs Dupuit-Thiem inverse;
                answer also on a 2x coarser grid (grid error vs stated precision)
  "plume"       max pumping Q of a supply well so that C at the well stays < C_LIM (GWF + GWT,
                SRC mass source upgradient and 80 m off-axis); scan first: C(Q) rises then falls
  "stream"      max pumping Q so that SFR flow at the gauge (last reach) stays >= QMIN_GAUGE
  "calib1"      fit one K to 6 noisy synthetic heads (truth K_TRUE_1), log10 K, least squares
  "calib2"      fit two K zones (west/east) to 6 heads spread over both zones (truth K_TRUE_2)
  "sensitivity" scaled sensitivities of the 6 heads to K1, K2, RCH; step-size scan
Variants (--variant) used as pitfall demonstrations / negative controls:
  drawdown: confined (linear: 1 run = bisection), cellcentre (P7), nowrite (P8), nocheck (P1: outer_maximum 2, status ignored)
  plume: naive (bisection over [0, Q_BIG] with no scan, P4)
  calib2: nonid (all observations in zone 1, P9), linear (no log transform, P12)
  sensitivity: loose (dvclose 1e-2 and rel_step 1e-5, P2)

Every mode writes WS/iterate_log.json (every run: params, normal termination, fresh outputs,
outputs; and the result) and leaves the FINAL model (at the answer / estimate) in WS itself, so
`python skills_v2/tools/check_all.py WS` checks it and `scripts/check_iterate.py WS` checks the loop.

Run:  python iterate_template.py --mode drawdown --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
import math
import shutil
import sys
import time
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True                             # no __pycache__ in the skill folder
sys.path.insert(0, str(HERE.parent))                       # tools_iterate.py
sys.path.insert(0, str(HERE.parents[1] / "tools"))         # mf6_read.py
import tools_iterate as ti  # noqa: E402
from mf6_read import pumped_concentration, sfr_flow, value_at  # noqa: E402

# ---------------------------------------------------------------- inputs (m, d)
# drawdown
K_DD, H0_DD, TOP_DD = 10.0, 20.0, 30.0      # m/d, initial = CHD head (base 0), m
L_DD, R_CHD = 1000.0, 480.0                 # m domain side; CHD on every cell with centre r >= R_CHD
DP = (123.0, 47.0)                          # protected point offset from the well (m); r = 131.67 m
S_LIM = 1.0                                 # m allowed drawdown at the protected point
Q_TOL = 2.0                                 # m3/d stated precision: not finer than the grid change (P5)
Q_BAD_DD = 2000.0                           # m3/d an infeasible pumping rate (checked)
# plume
NROW_P, NCOL_P, DX_P = 41, 81, 10.0
K_P, H_W, H_E = 20.0, 20.0, 18.0            # m/d, west / east CHD (confined, top 10, base 0)
WELL_P = (20, 50)                           # row, col of the supply well (x 505, y 205 from the south)
SRC_P = (12, 15)                            # row, col of the mass source (80 m north of the well axis)
MDOT, C_LIM = 100.0, 0.4                   # g/d source, g/m3 (mg/L) limit at the well
Q_TOL_P = 0.5                               # m3/d: dC/dQ ~ 0.006 per m3/d near the answer -> |C - C_LIM| < gtol
POR, AL, AT = 0.3, 10.0, 1.0
PER_P, NSTP_P = 20000.0, 100
Q_SCAN = [0, 25, 50, 75, 100, 150, 200, 300, 400, 600, 800, 1200]
Q_BIG = 1200.0                              # the naive bracket end
# stream
NROW_S, NCOL_S, DX_S = 30, 30, 50.0
K_S, H_EAST_S = 10.0, 11.0
SFR_COL, WELL_S = 2, (15, 8)                # stream column; well row, col (300 m east of the stream)
Q_IN_S, QMIN_GAUGE = 500.0, 400.0           # m3/d headwater inflow, required gauge flow
# calibration / sensitivity: 1000 x 500 m, CHD west at 10 m, recharge, pumping well, no-flow east
NROW_C, NCOL_C, DX_C = 20, 40, 25.0
RCH_C, Q_C, H_CHD_C = 5.0e-4, -150.0, 10.0
WELL_C = (10, 28)                           # x 712.5, y 237.5
X_ZONE = 500.0                              # zone 1: x < 500, zone 2: x >= 500
K_TRUE_1, K_TRUE_2 = 8.0, (5.0, 20.0)       # "hidden" truth
SIGMA, SEED = 0.02, 1                       # m noise of the observed heads
OBS_XY = [(150, 120), (350, 380), (430, 220), (620, 140), (780, 330), (900, 220)]
OBS_XY_ZONE1 = [(80, 60), (150, 120), (240, 400), (350, 380), (430, 220), (470, 90)]
DVCLOSE = 1e-8                              # tight: FD steps of 1 % must dominate the solver noise (P2)

GWF, GWT = "gwf", "gwt"
FAILED: list = []                           # problems to report; main() exits 1 if any


def _ims(sim, name, complexity="SIMPLE", dvclose=DVCLOSE):
    ims = flopy.mf6.ModflowIms(sim, complexity=complexity, outer_dvclose=dvclose, inner_dvclose=dvclose / 10,
                               outer_maximum=200, inner_maximum=300, filename=f"{name}.ims")
    return ims


def _oc(gwf):
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "ALL")])


# ================================================================ model builders
def build_drawdown(ws, exe, dx=10.0, confined=False, outer_maximum=200):
    n = int(round(L_DD / dx)) + 1
    if n % 2 == 0:
        n += 1
    c = n // 2
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    ims = _ims(sim, GWF, "MODERATE", 1e-6)
    ims.outer_maximum = outer_maximum
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True, newtonoptions=None if confined else "NEWTON")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=dx, delc=dx, top=TOP_DD, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=H0_DD)
    # unconfined: T falls with the head -> drawdown is NOT linear in Q (bisection needed)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0 if confined else 1, k=K_DD, save_specific_discharge=True)
    xc = (np.arange(n) + 0.5) * dx
    r = np.hypot(xc[None, :] - xc[c], xc[:, None] - xc[c])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, j), H0_DD] for i, j in zip(*np.where(r >= R_CHD))],
                            pname="CHD-1")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, c, c), -1.0]], pname="WEL-1")
    _oc(gwf)
    xw = yw = xc[c]                     # y from the south edge = same (symmetric grid)
    return sim, (xw, yw), (c, c)


def build_plume(ws, exe):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(PER_P, NSTP_P, 1.0)])
    ims_f = _ims(sim, GWF)                                   # GWF IMS first (gwt-builder P10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    sim.register_ims_package(ims_f, [GWF])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW_P, ncol=NCOL_P, delr=DX_P, delc=DX_P, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K_P, save_specific_discharge=True, save_saturation=True)
    chd = [[(0, i, 0), H_W, 0.0] for i in range(NROW_P)] + [[(0, i, NCOL_P - 1), H_E, 0.0] for i in range(NROW_P)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, *WELL_P), -1.0]], pname="WEL-1")
    _oc(gwf)
    ims_t = _ims(sim, GWT)
    ims_t.linear_acceleration = "BICGSTAB"
    gwt = flopy.mf6.ModflowGwt(sim, modelname=GWT, save_flows=True)
    sim.register_ims_package(ims_t, [GWT])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=NROW_P, ncol=NCOL_P, delr=DX_P, delc=DX_P, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    # XT3D stays on (the MF6 default; v2.7): xt3d_off drops the cross-dispersion terms of flow oblique to
    # the grid, and copies of this line into 2-D / 3-D models were wrong (step 2b HTR01 +13 %, HTR02 +18 %,
    # MTR05 -6 %). Turn it off only for 1-D flow along a grid axis (gwe P11).
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, diffc=0.0)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])   # clean inflow; WEL extracts
    flopy.mf6.ModflowGwtsrc(gwt, stress_period_data=[[(0, *SRC_P), MDOT]], pname="SRC-1")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{GWT}.ucn", budget_filerecord=f"{GWT}.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")],
                           printrecord=[("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)
    return sim


def build_stream(ws, exe):
    sys.path.insert(0, str(HERE.parents[1] / "sfr-builder" / "reference"))
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    ims = _ims(sim, GWF, "MODERATE", 1e-6)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    sim.register_ims_package(ims, [GWF])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW_S, ncol=NCOL_S, delr=DX_S, delc=DX_S, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.5)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K_S, save_specific_discharge=True)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, NCOL_S - 1), H_EAST_S] for i in range(NROW_S)],
                            pname="CHD-1")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, *WELL_S), -1.0]], pname="WEL-1")
    # SFR as in sfr-builder: Manning n needs time_conversion=86400 (sfr P1); reach 0 = headwater (north)
    rwid, rgrd, rbth, rhk, man = 5.0, 1e-3, 1.0, 1.0, 0.035
    pkd, conn = [], []
    for i in range(NROW_S):
        rtp = 9.8 - rgrd * DX_S * i
        pkd.append([i, (0, i, SFR_COL), DX_S, rwid, rgrd, rtp, rbth, rhk, man, 1 if i in (0, NROW_S - 1) else 2,
                    1.0, 0])
        conn.append([i] + ([i - 1] if i > 0 else []) + ([-(i + 1)] if i < NROW_S - 1 else []))
    flopy.mf6.ModflowGwfsfr(gwf, pname="SFR-1", nreaches=NROW_S, packagedata=pkd, connectiondata=conn,
                            perioddata={0: [[0, "INFLOW", Q_IN_S]]}, time_conversion=86400.0, length_conversion=1.0,
                            save_flows=True, stage_filerecord=f"{GWF}.sfr.stg", budget_filerecord=f"{GWF}.sfr.cbc")
    _oc(gwf)
    return sim


def build_calib(ws, exe, dvclose=DVCLOSE):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    _ims(sim, GWF, "SIMPLE", dvclose)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW_C, ncol=NCOL_C, delr=DX_C, delc=DX_C, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_CHD_C)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K_TRUE_1, save_specific_discharge=True)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, 0), H_CHD_C] for i in range(NROW_C)], pname="CHD-1")
    flopy.mf6.ModflowGwfrcha(gwf, recharge=np.full((NROW_C, NCOL_C), RCH_C), pname="RCH-1")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, *WELL_C), Q_C]], pname="WEL-1")
    _oc(gwf)
    return sim


def zone2_mask():
    xc = (np.arange(NCOL_C) + 0.5) * DX_C
    return np.broadcast_to(xc[None, :] >= X_ZONE, (NROW_C, NCOL_C))


def k_array(p):
    """p: [K] (1 zone) or [K1, K2] (west, east)."""
    if len(p) == 1:
        return np.full((NROW_C, NCOL_C), float(p[0]))
    return np.where(zone2_mask(), float(p[1]), float(p[0]))


# ================================================================ runner glue
def heads_at(ws, pts):
    ws = Path(ws)
    return np.array([value_at(ws / f"{GWF}.hds", ws / f"{GWF}.dis.grb", x, y) for x, y in pts])


def finish(runner: ti.Runner, ws: Path, params: dict, log: ti.IterLog, keep_runs: bool):
    """Rerun the model at the answer IN WS (the final model that check_all checks)."""
    runner.apply(runner.sim, params)
    runner.sim.set_sim_path(str(ws))
    runner.sim.write_simulation(silent=True)
    res = ti.run_mf6(ws, runner.exe, runner.outputs)
    log.data["final"] = {"params": ti._jsonable(params), "normal": res.normal, "fresh": res.fresh, "ws": "."}
    log.save()
    if not keep_runs:
        shutil.rmtree(ws / "_runs", ignore_errors=True)
    if not res.ok:
        FAILED.append(f"final run at {params} did not terminate normally:\n{res.tail}")
    return res


def mode_drawdown(ws, exe, variant, keep_runs):
    log = ti.IterLog(ws / "iterate_log.json", kind="bisection", mode="drawdown", variant=variant)
    confined = variant == "confined"

    def make(dx, sub):
        sim, (xw, yw), (r, c) = build_drawdown(ws / "_runs" / sub, exe, dx, confined,
                                               outer_maximum=2 if variant == "nocheck" else 200)
        xp, yp = xw + DP[0], yw + DP[1]
        ccx = (math.floor(xp / dx) + 0.5) * dx            # centre of the cell holding the point
        ccy = (math.floor(yp / dx) + 0.5) * dx
        qx, qy = (ccx, ccy) if variant == "cellcentre" else (xp, yp)

        def apply(s, p):
            w = s.get_model(GWF).get_package("WEL-1")
            w.stress_period_data.set_data({0: [[(0, r, c), -abs(p["Q"])]]})
            # PITFALL (P8): nowrite = set_data in memory only; MF6 keeps reading the old file.
            return [] if variant == "nowrite" else [w]

        def read(w):
            # PITFALL (P7): drawdown at the protected POINT (bilinear), not at the cell centre.
            return {"drawdown": H0_DD - float(value_at(Path(w) / f"{GWF}.hds", Path(w) / f"{GWF}.dis.grb", qx, qy))}

        return (ti.Runner(sim, apply, read, exe, outputs=[f"{GWF}.hds"], log=log, tag=None if dx == 10.0 else sub),
                (xp, yp, xw, yw))

    R, (xp, yp, xw, yw) = make(10.0, "dx10")
    if variant == "nocheck":
        # PITFALL (P1): a naive loop that ignores the run status reads UNCONVERGED (fresh) heads.
        def g(q):
            try:
                return R.run({"Q": q})["drawdown"]
            except ti.RunFailed:
                return H0_DD - float(value_at(R.ws / f"{GWF}.hds", R.ws / f"{GWF}.dis.grb", xp, yp))
    else:
        def g(q):
            return R.run({"Q": q})["drawdown"]
    t0 = time.time()
    b = ti.bisect_limit(g, 0.0, Q_BAD_DD, S_LIM, Q_TOL, sense="<=", raise_on_bracket=False)
    if "error" in b:
        FAILED.append(b["error"])
    t_bis = time.time() - t0
    r_p = math.hypot(*DP)
    out = {"x": b["x"], "x_beyond": b["x_beyond"], "g_x": b["g_x"], "g_beyond": b["g_beyond"], "xtol": Q_TOL,
           "error": b.get("error"),
           "limit": S_LIM, "sense": "<=", "n_runs": b["n_runs"], "seconds": round(t_bis, 2),
           "gtol": 0.01 * S_LIM, "parameter": "Q", "units": "m3/d"}
    if confined:
        T = K_DD * TOP_DD
        q1 = g(1.0)                           # linear model: s(Q) = Q * s(1)
        out["superposition_x"] = S_LIM / q1
        out["analytical"] = {"name": "Thiem", "x": ti.thiem_qmax(T, R_CHD, r_p, S_LIM)}
    else:
        out["analytical"] = {"name": "Dupuit-Thiem", "x": ti.dupuit_qmax(K_DD, H0_DD, R_CHD, r_p, S_LIM)}
        if variant == "":
            # PITFALL (P5): the answer moves with the grid; the stated precision must not be finer.
            R2, _ = make(20.0, "dx20")
            b2 = ti.bisect_limit(lambda q: R2.run({"Q": q})["drawdown"], 0.0, Q_BAD_DD, S_LIM, Q_TOL)
            out["grid_check"] = {"dx": [10.0, 20.0], "x": [b["x"], b2["x"]]}
    log.set(**out, constraint={"quantity": "drawdown_at", "x": xp, "y": yp, "h0": H0_DD,
                               "file": f"{GWF}.hds", "grb": f"{GWF}.dis.grb"})
    finish(R, ws, {"Q": b["x"]}, log, keep_runs)
    log.save()
    a = out["analytical"]
    print(f"mode=drawdown variant={variant or '-'} Qmax={b['x']:.2f} m3/d (+-{Q_TOL}) s={b['g_x']:.5f} "
          f"s_beyond={b['g_beyond']:.5f} runs={b['n_runs']} {a['name']}={a['x']:.2f} "
          + (f"Qmax_dx20={out['grid_check']['x'][1]:.2f}" if "grid_check" in out else "")
          + (f"superposition={out['superposition_x']:.2f}" if "superposition_x" in out else ""))


def mode_plume(ws, exe, variant, keep_runs):
    log = ti.IterLog(ws / "iterate_log.json", kind="bisection", mode="plume", variant=variant)
    sim = build_plume(ws / "_runs" / "w", exe)

    def apply(s, p):
        w = s.get_model(GWF).get_package("WEL-1")
        w.stress_period_data.set_data({0: [[(0, *WELL_P), -abs(p["Q"])]]})
        return [w]

    def read(w):
        return {"c_well": float(pumped_concentration(w, "WEL-1"))}

    R = ti.Runner(sim, apply, read, exe, outputs=[f"{GWF}.hds", f"{GWT}.ucn", f"{GWT}.cbc"], log=log)

    def g(q):
        if q <= 0:
            return 0.0                                        # no pumping: nothing extracted
        return R.run({"Q": q})["c_well"]
    if variant == "naive":
        # PITFALL (P4): assumes C rises with Q all the way to Q_BIG; no scan, no bracket check.
        a, b_, ga, gb = 0.0, Q_BIG, 0.0, g(Q_BIG)
        while b_ - a > Q_TOL_P:
            m = 0.5 * (a + b_)
            gm = g(m)
            if gm < C_LIM:
                a, ga = m, gm
            else:
                b_, gb = m, gm
        res = {"x": a, "x_beyond": b_, "g_x": ga, "g_beyond": gb}
        scan_xy = None
    else:
        xs, ys = ti.scan(g, Q_SCAN)
        mono = ti.is_monotone(xs, ys)
        scan_xy = {"x": xs, "g": ys, "monotone": mono}
        # first crossing of the limit on the scan -> bracket [last feasible, first infeasible]
        k = next(i for i in range(len(xs)) if ys[i] >= C_LIM)
        b = ti.bisect_limit(g, xs[k - 1], xs[k], C_LIM, Q_TOL_P, sense="<=", g_ok=ys[k - 1], g_bad=ys[k])
        res = {k2: b[k2] for k2 in ("x", "x_beyond", "g_x", "g_beyond")}
    out = dict(res, xtol=Q_TOL_P, limit=C_LIM, sense="<=", gtol=0.02 * C_LIM, parameter="Q", units="m3/d",
               n_runs=R.nruns, scan=scan_xy, strict=True)
    log.set(**out, constraint={"quantity": "pumped_concentration", "package": "WEL-1"})
    finish(R, ws, {"Q": res["x"]}, log, keep_runs)
    log.save()
    print(f"mode=plume variant={variant or '-'} Qmax={res['x']:.2f} m3/d (+-{Q_TOL_P}) C={res['g_x']:.6f} "
          f"C_beyond={res['g_beyond']:.6f} runs={R.nruns}"
          + (f" scan_monotone={scan_xy['monotone']} Cmax_scan={max(scan_xy['g']):.5f}" if scan_xy else ""))


def mode_stream(ws, exe, variant, keep_runs):
    log = ti.IterLog(ws / "iterate_log.json", kind="bisection", mode="stream", variant=variant)
    sim = build_stream(ws / "_runs" / "w", exe)

    def apply(s, p):
        w = s.get_model(GWF).get_package("WEL-1")
        w.stress_period_data.set_data({0: [[(0, *WELL_S), -abs(p["Q"])]]})
        return [w]

    def read(w):
        return {"gauge": float(sfr_flow(w, NROW_S))}       # 1-based reach: the last one

    R = ti.Runner(sim, apply, read, exe, outputs=[f"{GWF}.hds", f"{GWF}.sfr.cbc"], log=log)

    def g(q):
        return R.run({"Q": q})["gauge"]
    b = ti.bisect_limit(g, 0.0, 2000.0, QMIN_GAUGE, Q_TOL, sense=">=")
    out = {k: b[k] for k in ("x", "x_beyond", "g_x", "g_beyond", "n_runs")}
    out.update(xtol=Q_TOL, limit=QMIN_GAUGE, sense=">=", gtol=0.01 * QMIN_GAUGE, parameter="Q", units="m3/d",
               base_gauge=b["history"][0][1],
               # steady state: the gauge loses at most Q (depletion fraction <= 1)
               depletion_fraction=(b["history"][0][1] - b["g_x"]) / b["x"])
    log.set(**out, constraint={"quantity": "sfr_flow", "reach": NROW_S})
    finish(R, ws, {"Q": b["x"]}, log, keep_runs)
    log.save()
    print(f"mode=stream variant={variant or '-'} Qmax={b['x']:.2f} m3/d (+-{Q_TOL}) gauge={b['g_x']:.3f} "
          f"gauge_beyond={b['g_beyond']:.3f} gauge_Q0={b['history'][0][1]:.3f} "
          f"depletion_fraction={out['depletion_fraction']:.4f} runs={b['n_runs']}")


def synthetic_obs(pts, ptrue, ws, exe):
    """The hidden truth: run the model with the true K, add N(0, SIGMA) noise (seed SEED)."""
    sim = build_calib(ws, exe)
    sim.get_model(GWF).npf.k.set_data(k_array(ptrue))
    sim.write_simulation(silent=True)
    r = ti.run_mf6(ws, exe, [f"{GWF}.hds"])
    assert r.ok, r.tail
    h = heads_at(ws, pts)
    return h + np.random.default_rng(SEED).normal(0.0, SIGMA, h.size), h


def mode_calib(ws, exe, mode, variant, keep_runs):
    two = mode == "calib2"
    pts = OBS_XY_ZONE1 if variant == "nonid" else OBS_XY
    ptrue = list(K_TRUE_2) if two else [K_TRUE_1]
    names = ["K1", "K2"] if two else ["K"]
    h_obs, h_true = synthetic_obs(pts, ptrue, ws / "_runs" / "truth", exe)
    log = ti.IterLog(ws / "iterate_log.json", kind="calibration", mode=mode, variant=variant)
    sim = build_calib(ws / "_runs" / "w", exe)

    def apply(s, p):
        m = s.get_model(GWF)
        m.npf.k.set_data(k_array([p[n] for n in names]))
        return [m.npf]

    R = ti.Runner(sim, apply, lambda w: {"h": heads_at(w, pts)}, exe, outputs=[f"{GWF}.hds"], log=log)

    def resid(p):
        if np.any(np.asarray(p) <= 0):
            raise ti.RunFailed(f"non-positive K {p}")
        return R.run(dict(zip(names, p)))["h"] - h_obs
    p0 = [1.0] * len(names)                       # deliberately far from the truth
    t0 = time.time()
    # PITFALL (P12): fit log10 K (log_params=True); linear K overshoots to K <= 0 from a poor start.
    f = ti.fit(resid, p0, names, log_params=variant != "linear", sigma=SIGMA, rel_step=0.01)
    secs = time.time() - t0
    out = {"names": names, "p": f["p"], "ci95": f["ci95"], "se_log10": f["se"], "cond": f["cond"],
           "corr": f["corr"], "identifiable": f["identifiable"], "residuals": f["residuals"], "ssr": f["ssr"],
           "s": f["s"], "n": f["n"], "k": f["k"], "nfev": f["nfev"], "success": f["success"], "sigma": SIGMA,
           "truth": ptrue, "seconds": round(secs, 2), "n_runs": R.nruns, "cond_max": 1e3, "J": f["J"],
           "rel_step": 0.01, "log_params": variant != "linear",
           "obs": [{"x": x, "y": y, "h_obs": h, "h_true": ht} for (x, y), h, ht in zip(pts, h_obs, h_true)]}
    log.set(**out, constraint={"quantity": "heads", "file": f"{GWF}.hds", "grb": f"{GWF}.dis.grb"})
    finish(R, ws, dict(zip(names, f["p"])), log, keep_runs)
    log.save()
    ci = " ".join(f"{n}={p:.4g} [{lo:.4g}, {hi:.4g}]" for n, p, (lo, hi) in zip(names, f["p"], f["ci95"]))
    print(f"mode={mode} variant={variant or '-'} {ci} cond={f['cond']:.4g} s={f['s']:.3f} "
          f"rms={math.sqrt(np.mean(f['residuals'] ** 2)):.4f} m nfev={f['nfev']} runs={R.nruns} "
          f"identifiable={f['identifiable']}")


def mode_sensitivity(ws, exe, variant, keep_runs):
    loose = variant == "loose"
    log = ti.IterLog(ws / "iterate_log.json", kind="sensitivity", mode="sensitivity", variant=variant)
    sim = build_calib(ws / "_runs" / "w", exe, dvclose=1e-2 if loose else DVCLOSE)
    names = ["K1", "K2", "RCH"]
    p = np.array([*K_TRUE_2, RCH_C])

    def apply(s, pp):
        m = s.get_model(GWF)
        m.npf.k.set_data(k_array([pp["K1"], pp["K2"]]))
        m.rch.recharge.set_data({0: np.full((NROW_C, NCOL_C), pp["RCH"])})   # transient array: {kper: array}
        return [m.npf, m.rch]

    R = ti.Runner(sim, apply, lambda w: {"h": heads_at(w, OBS_XY)}, exe, outputs=[f"{GWF}.hds"], log=log)
    f = lambda pp: R.run(dict(zip(names, pp)))["h"]           # noqa: E731
    step = 1e-5 if loose else 0.01
    # PITFALL (P2): the FD step must move heads >> solver closure; compare two steps (here step and step/10)
    s1 = ti.sensitivities(f, p, names, sigma=SIGMA, rel_step=step)
    s2 = ti.sensitivities(f, p, names, sigma=SIGMA, rel_step=step / 10)
    out = {"names": names, "p": p, "rel_step": [step, step / 10], "dss": s1["dss"], "dss_half": s2["dss"],
           "css": s1["css"], "css_2": s2["css"], "rank": s1["rank"], "sigma": SIGMA, "n_runs": R.nruns,
           "dvclose": 1e-2 if loose else DVCLOSE}
    log.set(**out, constraint={"quantity": "heads"})
    finish(R, ws, dict(zip(names, p)), log, keep_runs)
    log.save()
    rel = np.max(np.abs(s1["css"] - s2["css"]) / np.abs(s1["css"]))
    print(f"mode=sensitivity variant={variant or '-'} css " + " ".join(f"{n}={c:.2f}" for n, c in zip(names, s1["css"]))
          + f" css(step/10) " + " ".join(f"{c:.2f}" for c in s2["css"]) + f" maxreldiff={rel:.3g} runs={R.nruns}")


VARIANTS = {"drawdown": ["", "confined", "cellcentre", "nowrite", "nocheck"], "plume": ["", "naive"],
            "stream": [""], "calib1": [""], "calib2": ["", "nonid", "linear"], "sensitivity": ["", "loose"]}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="drawdown", choices=list(VARIANTS))
    ap.add_argument("--variant", default="")
    ap.add_argument("--ws", default="iterate_ws")
    ap.add_argument("--exe", default="mf6")
    ap.add_argument("--keep-runs", action="store_true", help="keep WS/_runs (the iteration workspaces)")
    a = ap.parse_args()
    if a.variant not in VARIANTS[a.mode]:
        raise SystemExit(f"--variant for {a.mode}: one of {VARIANTS[a.mode]}")
    ws = Path(a.ws).resolve()
    if ws.exists():
        shutil.rmtree(ws)                      # PITFALL (P1): never start on top of old output files
    ws.mkdir(parents=True)
    exe = str(Path(a.exe).resolve()) if Path(a.exe).exists() else a.exe
    if a.mode == "drawdown":
        mode_drawdown(ws, exe, a.variant, a.keep_runs)
    elif a.mode == "plume":
        mode_plume(ws, exe, a.variant, a.keep_runs)
    elif a.mode == "stream":
        mode_stream(ws, exe, a.variant, a.keep_runs)
    elif a.mode in ("calib1", "calib2"):
        mode_calib(ws, exe, a.mode, a.variant, a.keep_runs)
    else:
        mode_sensitivity(ws, exe, a.variant, a.keep_runs)
    if FAILED:
        print("TEMPLATE PROBLEMS (see iterate_log.json; run scripts/check_iterate.py):\n  " + "\n  ".join(FAILED))
        raise SystemExit(1)


if __name__ == "__main__":
    main()
