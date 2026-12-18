"""Verified MODFLOW 6 API template (libmf6 6.8.1 through modflowapi 1.0.1 / xmipy 1.5.0, flopy 3.11.0).
Copy and edit. Helpers: ../tools_api.py (imported below). Units: m and DAYS; the bucket model in mm.

Model (every mode): one confined layer, 31 x 31 cells of 50 m, K 10 m/d, b 20 m (T 200 m2/d), Ss 1e-5 1/m,
CHD 10 m on the west and east columns, a well in row 15 col 15 (0-based), 4 stress periods of 10 d with
10 steps of 1 d. Control (monitoring) cell row 15 col 18: 150 m east of the well.

Modes (SKILL.md section 1):
  "plain"     API loop, nothing changed: heads = the plain mf6 run (replay max |dh| = 0)
  "cutoff"    the well pumps its demand (-800, -1500, -1500, -500 m3/d per period) unless the head at the
              control cell would fall below H_LIMIT in THIS step: then it is off for the step (rule
              evaluated inside the step: solve with the demand, if h < limit set q = 0 and solve again)
  "throttle"  the same, but the rate is reduced just enough that h_ctrl = H_LIMIT (secant on q inside
              the step's outer iterations; custom convergence: the step ends only when MF6 has converged
              AND the rule is satisfied)
  "bucket"    a soil-water bucket (mm) on a 550 x 550 m field around the well, coupled every step: its
              percolation is the field's recharge (RCH) and its irrigation is pumped by the well (WEL);
              the bucket + aquifer water balance closes
  "highlevel" the throttle rule through modflowapi.run_simulation callbacks (ApiSimulation / ApiModel /
              package objects), compared with the low-level throttle run (same q and heads)
Every mode writes WS/api_log.json and WS/api_final_x.npy (read by scripts/check_api.py) and, for the
rule and bucket modes, rewrites the API-set stresses into the WS input files as stepwise time series,
so the plain mf6 run on WS reproduces the API run (P5). The rule modes also build the manual
stress-period equivalent (one period per step, rates from the log) and compare the heads.

--variant reproduces a pitfall (details.md) for the selftest negative controls; leave it at "none":
  cutoff:   lag          rule decided from the PREVIOUS step's head (no in-step re-solve)
  throttle: no_writeback API rates not written back into the input files (P5)
  plain:    no_finalize  finalize() never called (process ends with os._exit, as a crash or raw ctypes) (P6)
  bucket:   mm           recharge set in mm/d instead of m/d (P11)
            early        stresses set BEFORE prepare_time_step: the period input overwrites them (P3)
            late         stresses set after the step converged: heads lag, budget does not (P3, P9)
            ts8          write-back with flopy's default TS format (8 decimals: 0.002149125 -> 0.00214912) (P5)

Run:  python api_template.py --mode throttle --ws /path/to/ws [--lib /path/to/libmf6.so] [--exe /path/to/mf6]
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent))                         # tools_api.py
import tools_api as ta  # noqa: E402

GWF = "gwf"                     # flopy name; MF6 memory addresses use "GWF" (upper case, P14)
WEL, RCH = "WEL-1", "RCH-1"     # pnames: set them; flopy's defaults (wel_0, chd_0) become WEL_0, CHD_0 (P14)
NROW = NCOL = 31
DX = 50.0
K, TOP, BOT, SS = 10.0, 0.0, -20.0, 1e-5
H0 = 10.0                       # m: initial head and CHD on the west and east columns
NPER, PERLEN, NSTP = 4, 10.0, 10
DEMAND = [-800.0, -1500.0, -1500.0, -500.0]   # m3/d per stress period (q < 0 pumps)
WELL = (0, 15, 15)              # 0-based (layer, row, col)
CTRL = (0, 15, 18)              # control cell, 150 m east of the well
H_LIMIT = 8.0                   # m: the head at the control cell must stay >= H_LIMIT while the well pumps
H_TOL = 1e-5                    # m: rule tolerance (>> IMS dvclose 1e-8)
DVCLOSE, MXITER = 1e-8, 100     # IMS; MXITER also bounds the rule's re-solves (P8: the API does not enforce it)

# bucket (mm and d): field rows/cols 10..20 around the well (121 cells, 302 500 m2)
FIELD = [(0, r, c) for r in range(10, 21) for c in range(10, 21)]
RAIN = {2: 30.0, 3: 15.0, 9: 40.0, 17: 25.0, 18: 30.0, 26: 50.0, 33: 20.0}   # mm on day n (step [n, n+1])
PET, SMAX, FC, S0 = 6.0, 150.0, 100.0, 90.0   # mm/d potential ET; mm capacity, field capacity, initial storage
TRIGGER, IRR, KDRAIN = 85.0, 8.0, 0.3         # irrigate IRR mm/d while S < TRIGGER; drainage KDRAIN (S - FC) /d
MM = 1.0e-3                                   # PITFALL (P11): m per mm. MF6 has no units: recharge is m/d


# ================================================================ model
def build(ws: Path, exe: str, bucket: bool = False, nper_manual: list | None = None):
    """The flopy model. nper_manual = per-step WEL rates: the manual stress-period equivalent (one period per
    step, 1 step each) used to verify a rule run."""
    if ws.exists():
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    if nper_manual is None:
        flopy.mf6.ModflowTdis(sim, nper=NPER, perioddata=[(PERLEN, NSTP, 1.0)] * NPER, time_units="days")
    else:
        n = len(nper_manual)
        flopy.mf6.ModflowTdis(sim, nper=n, perioddata=[(PERLEN / NSTP, 1, 1.0)] * n, time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=DVCLOSE, outer_maximum=MXITER,
                         inner_dvclose=1e-10, rcloserecord=1e-6)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=NROW, ncol=NCOL, delr=DX, delc=DX, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, k=K)
    flopy.mf6.ModflowGwfsto(gwf, ss=SS, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, r, c), H0] for r in range(NROW) for c in (0, NCOL - 1)],
                            pname="CHD-1")
    if nper_manual is not None:
        spd = {k: [[WELL, float(q)]] for k, q in enumerate(nper_manual)}
    elif bucket:
        spd = {k: [[WELL, 0.0]] for k in range(NPER)}    # placeholders, one block per period: the bucket sets q
    else:
        spd = {k: [[WELL, DEMAND[k]]] for k in range(NPER)}
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=spd, pname=WEL, save_flows=True)
    if bucket:
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data={k: [[c, 0.0] for c in FIELD] for k in range(NPER)},
                                pname=RCH, save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    return sim


def ctrl_xy():
    return (CTRL[2] + 0.5) * DX, (NROW - CTRL[1] - 0.5) * DX      # y from the SOUTH edge (mf6_read convention)


# ================================================================ rules evaluated inside a time step
class Rule:
    """cutoff / throttle on the WEL rate from the control-cell head. evaluate() is called after every
    CONVERGED solve; it returns True to accept the step or sets a new q (live pointer) and returns False."""

    def __init__(self, kind, q_ptr, x, ic):
        self.kind, self.q, self.x, self.ic = kind, q_ptr, x, ic

    def start(self, demand):
        self.demand, self.pts, self.h_trial = demand, [], None
        self.q[0] = demand

    def evaluate(self) -> bool:
        q, h = float(self.q[0]), float(self.x[self.ic])
        if self.h_trial is None:
            self.h_trial = h                                  # head with the full demand (logged)
        if q == self.demand and h >= H_LIMIT - H_TOL:
            return True                                       # demand is fine
        if q == 0.0 and (self.kind == "cutoff" or h < H_LIMIT):
            return True                                       # off: nothing more to do
        if self.kind == "throttle" and abs(h - H_LIMIT) <= H_TOL:
            return True                                       # rate reduced to the limit
        self.pts.append((q, h))
        if self.kind == "cutoff" or len(self.pts) == 1:
            q_new = 0.0                                       # cutoff; throttle: second point at q = 0
        else:
            (q1, h1), (q2, h2) = self.pts[-2], self.pts[-1]
            q_new = q2 + (H_LIMIT - h2) * (q2 - q1) / (h2 - h1) if h2 != h1 else q2
        self.q[0] = min(0.0, max(self.demand, q_new))         # never more than the demand, never inject
        return False


# ================================================================ low-level loop
def run_lowlevel(ws: Path, lib: str, mode: str, variant: str = "none") -> dict:
    """The API loop: prepare_time_step / set stresses / prepare_solve / solve until converged / finalize."""
    log = ta.ApiLog(ws, mode, variant=variant, lib=lib, model=GWF)
    api = ta.open_api(lib, ws)          # PITFALL (P12): the API runs in the simulation folder (working_directory)
    finalized = False
    try:
        log.set("mf6_version", api.get_version())
        # PITFALL (P14): addresses are "MODEL/PACKAGE/VARIABLE" in UPPER case (ta.address checks them)
        # PITFALL (P1): WEL's rate is Q, RCH's is RECHARGE; BOUND exists but MF6 6.8.1 does not read it
        # PITFALL (P2): get_value_ptr is a live view (writes reach MF6); get_value is a copy (writes are lost)
        x = ta.live(api, "X", GWF)
        q = ta.live(api, "Q", GWF, WEL)
        # PITFALL (P4): X is indexed by 0-based REDUCED node; NODELIST holds 1-based nodes
        ic = ta.x_index(api, GWF, CTRL, (1, NROW, NCOL))
        mxiter = int(api.get_value("SLN_1/MXITER")[0])
        xc, yc = ctrl_xy()
        log.set("ctrl", {"cellid": CTRL, "x_index": ic, "x": xc, "y": yc})
        log.series(WEL, ta.address(api, "Q", GWF, WEL), "q", [WELL], term="WEL")
        rch = None
        if mode == "bucket":
            rch = ta.live(api, "RECHARGE", GWF, RCH)
            log.series(RCH, ta.address(api, "RECHARGE", GWF, RCH), "recharge", FIELD, term="RCH")
            log.set("bucket", {"area": len(FIELD) * DX * DX, "units": "mm, mm/d", "smax": SMAX, "fc": FC,
                               "pet": PET, "trigger": TRIGGER, "irr": IRR, "kdrain": KDRAIN, "s0": S0,
                               "mm_to_m": MM})
        if mode in ("cutoff", "throttle"):
            log.set("rule", {"kind": mode, "well": WEL, "limit": H_LIMIT, "htol": H_TOL})
        rule = Rule(mode, q, x, ic) if mode in ("cutoff", "throttle") else None
        S = S0
        nstep, h_prev = 0, H0
        while api.get_current_time() < api.get_end_time():
            pending = None
            if mode == "bucket" and variant == "early":
                pending = bucket_fluxes(S, nstep, api.get_time_step() or PERLEN / NSTP)
                apply_bucket(pending, q, rch, variant)        # PITFALL (P3): before prepare_time_step: a new
                                                              # period's input overwrites it
            # PITFALL (P7): the dt argument is ignored; after prepare_time_step the clock is at the END of the step
            api.prepare_time_step(api.get_time_step())
            t1, dt = api.get_current_time(), api.get_time_step()
            t0 = t1 - dt
            kper, kstp = int(api.get_value("TDIS/KPER")[0]), int(api.get_value("TDIS/KSTP")[0])   # 1-based
            row = {"kper": kper, "kstp": kstp, "t0": t0, "t1": t1, "dt": dt}
            accept = None
            if rule is not None:
                demand = DEMAND[kper - 1]
                if variant == "lag":                          # decided from the previous step's head
                    q[0] = demand if h_prev >= H_LIMIT else 0.0
                    rule.demand, rule.h_trial = demand, None
                else:
                    rule.start(demand)                        # PITFALL (P3): set after prepare_time_step
                    accept = rule.evaluate
            if mode == "bucket":
                if variant == "early":
                    fl = pending
                else:
                    fl = bucket_fluxes(S, int(round(t0)), dt)  # the step is [t0, t1]: t0 = t1 - dt (P7)
                    if variant != "late":
                        apply_bucket(fl, q, rch, variant)
            api.prepare_solve(1)
            # PITFALL (P8, P9): you own the outer loop: check convergence yourself, and end the step only
            # when MF6 converged with the stresses you set (rule evaluated on converged heads)
            conv, iters, evals = ta.solve_step(api, 1, mxiter, accept)
            if mode == "bucket" and variant == "late":
                apply_bucket(fl, q, rch, variant)             # PITFALL (P3, P9): after convergence = lag + budget error
            api.finalize_solve(1)
            api.finalize_time_step()
            h = float(x[ic])
            row.update(converged=bool(conv), iters=iters, evals=evals, h_ctrl=h, q=float(q[0]), budget={WEL: float(q[0])})
            if rule is not None:
                row.update(demand=rule.demand, h_trial=rule.h_trial if rule.h_trial is not None else h)
            if mode == "bucket":
                row.update({k: fl[k] for k in ("P", "ET", "I", "R", "S0", "S1")})
                row["recharge"] = float(rch[0])
                # what the aquifer must receive (m3/d), from the bucket physics (mm/d -> m/d by MM)
                row["budget"] = {WEL: -fl["I"] * MM * len(FIELD) * DX * DX, RCH: fl["R"] * MM * len(FIELD) * DX * DX}
                S = fl["S1"]
            if not conv:
                raise RuntimeError(f"step {kstp} of period {kper} did not converge in {iters} iterations")
            log.step(**row)
            h_prev = h
            nstep += 1
        log.final(api, GWF)                                   # X in memory, before finalize
        if variant == "no_finalize":
            log.save(finalized=False)
            os._exit(0)                                       # PITFALL (P6): a crash / raw ctypes: never finalized
        api.finalize()                                        # PITFALL (P6): flushes and writes Normal termination
        finalized = True
    finally:
        if not finalized and variant != "no_finalize":
            try:
                api.finalize()
            except Exception:                                 # noqa: BLE001
                pass
    log.save(finalized=True)
    return log.data


def bucket_fluxes(S, day, dt):
    """Explicit bucket step (mm, mm/d): rain of the step, ET, irrigation and drainage from S at the step start;
    overflow above SMAX joins the drainage. S1 - S0 = (P + I - ET - R) dt exactly."""
    P = RAIN.get(day, 0.0) / dt
    ET = PET * min(1.0, S / FC)
    I = IRR if S < TRIGGER else 0.0
    R = KDRAIN * max(S - FC, 0.0)
    S1 = S + (P + I - ET - R) * dt
    if S1 > SMAX:
        R += (S1 - SMAX) / dt
        S1 = SMAX
    return {"P": P, "ET": ET, "I": I, "R": R, "S0": S, "S1": S1}


def apply_bucket(fl, q, rch, variant):
    area = len(FIELD) * DX * DX
    q[0] = -fl["I"] * MM * area                               # m3/d pumped for irrigation
    # PITFALL (P11): the API has no units (get_var_units is not implemented); recharge must be m/d
    rch[:] = fl["R"] if variant == "mm" else fl["R"] * MM


# ================================================================ high-level (modflowapi callbacks)
def run_highlevel(ws: Path, lib: str) -> dict:
    """The throttle rule through modflowapi.run_simulation. Callbacks: timestep_start (after prepare_solve)
    sets the demand; iteration_end evaluates the rule after each CONVERGED solve (SLN_1/ICNVG) and holds
    convergence (sim.allow_convergence = False) while q changes; timestep_end logs."""
    from modflowapi import Callbacks, run_simulation
    log = ta.ApiLog(ws, "highlevel", lib=lib, model=GWF)
    xc, yc = ctrl_xy()
    log.set("ctrl", {"cellid": CTRL, "x": xc, "y": yc})
    log.set("rule", {"kind": "throttle", "well": WEL, "limit": H_LIMIT, "htol": H_TOL})
    log.series(WEL, "GWF/WEL-1/Q", "q", [WELL], term="WEL")
    st = {}

    def q_get(wel):
        return float(wel.stress_period_data.values["q"][0])

    def q_set(wel, v):
        rec = wel.stress_period_data.values                   # recarray: nodelist as 0-based (l, r, c)
        rec["q"] = v
        wel.stress_period_data.values = rec

    def callback(sim, step):
        if step == Callbacks.initialize:
            # PITFALL (P10): stress_period_data is None here (nothing read yet); kper/kstp are 0-based;
            # iteration_end is not told whether the solve converged: read SLN_1/ICNVG
            st["model"] = sim.get_model(GWF)
            st["mf6"] = sim.mf6
            log.set("mf6_version", sim.mf6.get_version())
        elif step == Callbacks.timestep_start:
            wel = st["model"].get_package(WEL.lower())
            st.update(wel=wel, demand=DEMAND[sim.kper], pts=[], h_trial=None, evals=0)
            q_set(wel, st["demand"])
            sim.allow_convergence = True
        elif step == Callbacks.iteration_end:
            if not st["mf6"].get_value("SLN_1/ICNVG")[0]:     # the callback is not told whether solve converged
                return
            st["evals"] += 1
            wel, h = st["wel"], float(st["model"].X[CTRL])    # X in user (layer, row, col) shape
            q, dem = q_get(wel), st["demand"]
            st["h_trial"] = h if st["h_trial"] is None else st["h_trial"]
            ok = (q == dem and h >= H_LIMIT - H_TOL) or (q == 0.0 and h < H_LIMIT) or abs(h - H_LIMIT) <= H_TOL
            if ok:
                sim.allow_convergence = True
                return
            st["pts"].append((q, h))
            if len(st["pts"]) == 1:
                q_new = 0.0
            else:
                (q1, h1), (q2, h2) = st["pts"][-2], st["pts"][-1]
                q_new = q2 + (H_LIMIT - h2) * (q2 - q1) / (h2 - h1) if h2 != h1 else q2
            q_set(wel, min(0.0, max(dem, q_new)))
            sim.allow_convergence = False                     # keep iterating with the new rate
        elif step == Callbacks.timestep_end:
            mf6 = st["mf6"]
            t1, dt = mf6.get_current_time(), mf6.get_time_step()   # PITFALL (P15): sim.totim raises AttributeError
            q = q_get(st["wel"])
            log.step(kper=sim.kper + 1, kstp=sim.kstp + 1, t0=t1 - dt, t1=t1, dt=dt, converged=bool(mf6.get_value("SLN_1/ICNVG")[0]),
                     iters=sim.iteration + 1, evals=st["evals"], h_ctrl=float(st["model"].X[CTRL]), q=q,
                     demand=st["demand"], h_trial=st["h_trial"], budget={WEL: q})
        elif step == Callbacks.finalize:
            np.save(ws / ta.XFILE, mf6_x(st["mf6"]))
            log.data["final_x"] = ta.XFILE

    run_simulation(lib, str(ws), callback)
    log.save(finalized=True)
    return log.data


def mf6_x(mf6):
    return mf6.get_value("GWF/X")


# ================================================================ write-back, manual equivalent, replay
def write_back(sim, ws: Path, data: dict) -> None:
    """PITFALL (P5): API-set stresses are not in the input files: write them as stepwise time series."""
    steps = data["steps"]
    times = [s["t0"] for s in steps] + [steps[-1]["t1"]]
    exact = data["meta"].get("variant") != "ts8"
    ta.write_back_ts(sim, GWF, WEL, [WELL], times, [s["q"] for s in steps], exact=exact)
    data["writeback"][WEL] = "stepwise TS"
    if data["mode"] == "bucket":
        ta.write_back_ts(sim, GWF, RCH, FIELD, times, [s["recharge"] for s in steps], exact=exact)
        data["writeback"][RCH] = "stepwise TS"


def manual_equivalent(ws: Path, exe: str, data: dict) -> float:
    """One stress period per step with the logged rates, run with the plain mf6: max |dh| vs the API run."""
    tmp = Path(tempfile.mkdtemp(prefix="api_manual_"))
    try:
        build(tmp / "m", exe, nper_manual=[s["q"] for s in data["steps"]])
        p = subprocess.run([exe], cwd=tmp / "m", capture_output=True, text=True)
        if ta.NORMAL not in p.stdout:
            return float("inf")
        a = flopy.utils.HeadFile(str(ws / f"{GWF}.hds")).get_alldata()
        b = flopy.utils.HeadFile(str(tmp / "m" / f"{GWF}.hds")).get_alldata()
        return float(np.abs(a - b).max()) if a.shape == b.shape else float("inf")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="throttle", choices=["plain", "cutoff", "throttle", "bucket", "highlevel"])
    ap.add_argument("--ws", default="api_ws")
    ap.add_argument("--lib", default=None, help="libmf6.so (default: next to --exe, else <repo>/.bin)")
    ap.add_argument("--exe", default=str(HERE.parents[2] / ".bin" / "mf6"), help="mf6 for the standalone comparisons")
    ap.add_argument("--variant", default="none", choices=["none", "lag", "no_writeback", "no_finalize", "mm", "early", "late",
                                                       "ts8"])
    a = ap.parse_args()
    ws = Path(a.ws).resolve()
    exe = str(Path(a.exe).resolve())
    lib = ta.find_libmf6(a.lib, exe)
    sim = build(ws, exe, bucket=a.mode == "bucket")
    if a.mode == "highlevel":
        data = run_highlevel(ws, lib)
        twin = Path(tempfile.mkdtemp(prefix="api_lowlevel_")) / "ws"
        try:                                                  # PITFALL (P13): one simulation open at a time
            build(twin, exe)
            low = run_lowlevel(twin, lib, "throttle")
            dh = np.abs(flopy.utils.HeadFile(str(ws / f"{GWF}.hds")).get_alldata()
                        - flopy.utils.HeadFile(str(twin / f"{GWF}.hds")).get_alldata()).max()
            dq = max(abs(s["q"] - t["q"]) for s, t in zip(data["steps"], low["steps"]))
            data["compare"].update(lowlevel_max_dh=float(dh), lowlevel_max_dq=float(dq))
        finally:
            shutil.rmtree(twin.parent, ignore_errors=True)
    else:
        data = run_lowlevel(ws, lib, a.mode, a.variant)
    if a.mode in ("cutoff", "throttle", "highlevel"):
        data["compare"]["manual_sp_max_dh"] = manual_equivalent(ws, exe, data)
    if a.mode != "plain" and a.variant != "no_writeback":
        write_back(sim, ws, data)
    rp = ta.replay(ws, exe)
    data["compare"]["replay_max_dh"] = rp["max_dh"]
    (ws / ta.LOG).write_text(json.dumps(ta._js(data), indent=1))
    st = data["steps"]
    qs = np.array([s["q"] for s in st])
    line = (f"mode={a.mode} variant={a.variant} steps={len(st)} h_ctrl_min={min(s['h_ctrl'] for s in st):.6f} "
            f"q_total={qs.sum() * PERLEN / NSTP:.3f} n_reduced={int(sum(s['q'] != s.get('demand', s['q']) for s in st))} "
            f"replay_max_dh={rp['max_dh']:.3e}")
    for k, v in data["compare"].items():
        if k != "replay_max_dh":
            line += f" {k}={v:.3e}"
    if a.mode == "bucket":
        A = len(FIELD) * DX * DX
        line += (f" P={sum(s['P'] * s['dt'] for s in st):.3f} ET={sum(s['ET'] * s['dt'] for s in st):.4f} "
                 f"I={sum(s['I'] * s['dt'] for s in st):.3f} R={sum(s['R'] * s['dt'] for s in st):.4f} "
                 f"S_end={st[-1]['S1']:.4f} rch_m3={sum(s['R'] * s['dt'] for s in st) * MM * A:.3f}")
    print(line)


if __name__ == "__main__":
    main()
