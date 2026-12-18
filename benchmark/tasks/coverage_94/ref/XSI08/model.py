"""XSI08 reference: smallest injection rate of a hydraulic barrier that holds the sea-water wedge (delivered
constant-density cross-section model, made variable-density; ATS; search on the injection rate).

    python model.py       loads tasks/coverage_94/inputs/XSI08/model, runs the no-barrier case and the search, writes answer.json
Units: feet, days, TDS in mg/L; injection in acre-ft per year per 1,000 ft of coast.
"""
import csv
import json
import re
import shutil
import time
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parents[1] / "inputs" / "XSI08"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

# ---- values stated in the request -------------------------------------------------------------------------
RHO_F, RHO_S = 62.4, 64.0            # lb/ft3 (fresh water, sea water of 35,000 mg/L)
TDS_SEA = 35000.0
YEAR = 365.25
AFY = 43560.0 / YEAR                 # ft3/d per acre-ft/yr  (119.26)
T_PRE, T_OP = 3.0, 22.0              # years: 2025-2028 without the barrier, 2028-2050 with it
X_HOLD = 3000.0                      # ft: the toe must be at or seaward of this line on 1 January 2050
Q_STEP = 5.0                         # acre-ft/yr (search resolution)


def read_barrier():
    d = {r["item"]: r["value"] for r in csv.DictReader(open(INPUTS / "barrier.csv"))}
    assert d["injection_start"] == "2028-01-01"
    return dict(x=float(d["barrier_line_x"]), tds=float(d["injected_water_tds"]), top=float(d["screen_top"]),
                bot=float(d["screen_bottom"]), qmax=float(d["maximum_plant_capacity"]))


def build(ws, q_afy, density="lbft3", ats="both_periods", injection="own_package", ssm_barrier=True, afy=AFY,
          start_year=T_PRE, dtmax=None, nstp_fixed=None):
    ws = Path(ws)
    shutil.rmtree(ws, ignore_errors=True)
    shutil.copytree(INPUTS / "model", ws, dirs_exist_ok=True)
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), exe_name=MF6, verbosity_level=0)
    gwf, gwt = sim.get_model("gwf"), sim.get_model("gwt")
    b = read_barrier()
    dis = gwf.dis
    nlay, ncol = dis.nlay.get_data(), dis.ncol.get_data()
    dx = float(dis.delr.array[0])
    xc = (np.arange(ncol) + 0.5) * dx
    top, botm = float(dis.top.array[0, 0]), dis.botm.array[:, 0, 0]
    ztop = np.concatenate([[top], botm[:-1]])
    k = gwf.npf.k.array[:, 0, :]
    # ---- variable density: sea water 64.0 lb/ft3 at 35,000 mg/L, fresh water 62.4 lb/ft3 (any consistent unit works)
    ocean = gwf.get_package("OCEAN")
    rows = ocean.stress_period_data.get_data(0)
    names = [n.upper() for n in rows.dtype.names]
    assert len(rows) == nlay and "TDS" in names and "DENSITY" not in names
    if density == "lbft3":
        gwf.remove_package("OCEAN")
        g = [(tuple(r["cellid"]), float(r["bhead"]), float(r["cond"]), float(r["tds"]), RHO_S) for r in rows]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=g, auxiliary=["TDS", "DENSITY"], pname="OCEAN", filename="gwf.ghb")
        flopy.mf6.ModflowGwfbuy(gwf, denseref=RHO_F, packagedata=[(0, (RHO_S - RHO_F) / TDS_SEA, 0.0, "gwt", "TDS")])
    elif density == "species_aux_only":   # alternative: no DENSITY column, BUY species aux name = name of the delivered aux column
        flopy.mf6.ModflowGwfbuy(gwf, denseref=RHO_F, packagedata=[(0, (RHO_S - RHO_F) / TDS_SEA, 0.0, "gwt", "TDS")])
    elif density == "aux_name_mismatch":  # TRAP: BUY species aux called CONCENTRATION, the ocean column is called TDS
        flopy.mf6.ModflowGwfbuy(gwf, denseref=RHO_F, packagedata=[(0, (RHO_S - RHO_F) / TDS_SEA, 0.0, "gwt", "CONCENTRATION")])
    elif density == "denseref_default":   # TRAP: slope in lb/ft3 per mg/L, DENSEREF left at 1000
        flopy.mf6.ModflowGwfbuy(gwf, packagedata=[(0, (RHO_S - RHO_F) / TDS_SEA, 0.0, "gwt", "TDS")])
    elif density == "none":               # the delivered constant-density model
        pass
    else:
        raise ValueError(density)
    # ---- time: 2025-2028 without, 2028-2050 with the barrier; ATS as delivered, listed for BOTH periods
    two = start_year > 0
    pd = ([(start_year * YEAR, 1, 1.0)] if two else []) + [((T_PRE + T_OP - start_year) * YEAR, 1, 1.0)]
    a0 = sim.tdis.ats.perioddata.get_data()[0]
    arec = [float(a0[i]) for i in range(1, 6)]
    if dtmax:
        arec[2] = dtmax
    sim.tdis.nper = len(pd)
    if nstp_fixed:                         # check: fixed steps, no ATS
        sim.tdis.perioddata = [(p[0], int(round(p[0] / nstp_fixed)), 1.0) for p in pd]
        sim.tdis.ats.maxats = 1
        sim.tdis.ats.perioddata = [(99, *arec)]     # an entry for a period that does not exist: ATS inactive
    else:
        sim.tdis.perioddata = pd
        if ats == "both_periods":
            sim.tdis.ats.maxats = len(pd)
            sim.tdis.ats.perioddata = [(i, *arec) for i in range(len(pd))]
        # ats == "as_delivered": TRAP, only period 1 is listed -> period 2 is ONE time step of 22 years
    # ---- barrier: injection over the screened layers of the barrier column in proportion to Kh
    jb = int(np.argmin(np.abs(xc - b["x"])))
    assert abs(xc[jb] - b["x"]) < 1e-6
    lays = [i for i in range(nlay) if ztop[i] <= b["top"] + 1e-6 and botm[i] >= b["bot"] - 1e-6]
    assert len(lays) == 20
    kb = k[lays, jb]
    q = q_afy * afy
    inj = [((i, 0, jb), q * kb[n] / kb.sum(), b["tds"]) for n, i in enumerate(lays)]
    per_inj = len(pd) - 1
    if q_afy > 0:
        if injection == "own_package":
            flopy.mf6.ModflowGwfwel(gwf, stress_period_data={per_inj: inj}, auxiliary=["TDS"], pname="BARRIER", filename="gwf.barrier.wel")
            if ssm_barrier:
                gwt.remove_package("ssm")
                flopy.mf6.ModflowGwtssm(gwt, sources=[("OCEAN", "AUX", "TDS"), ("INLAND", "AUX", "TDS"), ("BARRIER", "AUX", "TDS")])
        elif injection == "replaces_wells":    # TRAP: injection written as a new PERIOD block of the delivered WELLS package
            prod = gwf.get_package("WELLS").stress_period_data.get_data(0)
            gwf.remove_package("WELLS")
            p0 = [(tuple(r["cellid"]), float(r["q"]), 0.0) for r in prod]
            flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: p0, per_inj: inj}, auxiliary=["TDS"], pname="WELLS", filename="gwf.wel")
            gwt.remove_package("ssm")
            flopy.mf6.ModflowGwtssm(gwt, sources=[("OCEAN", "AUX", "TDS"), ("INLAND", "AUX", "TDS"), ("WELLS", "AUX", "TDS")])
    prod = gwf.get_package("WELLS").stress_period_data.get_data(0)
    gwt.remove_package("oc")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    return sim, dict(xc=xc, prod=prod, nper=len(pd))


def toe(c_bottom, xc):
    """x (ft from the ocean outcrop) of TDS = 17,500 mg/L in the bottom layer: linear interpolation between cell
    centres, crossing farthest inland."""
    thr = 0.5 * TDS_SEA
    if c_bottom.max() < thr:          # the bottom layer holds no water above 17,500 mg/L: the wedge is at the outcrop
        return 0.0
    for j in range(len(xc) - 1, 0, -1):
        if c_bottom[j] < thr <= c_bottom[j - 1]:
            return float(xc[j - 1] + (thr - c_bottom[j - 1]) / (c_bottom[j] - c_bottom[j - 1]) * (xc[j] - xc[j - 1]))
    return float("nan")


def run(ws, q_afy, **opt):
    sim, g = build(ws, q_afy, **opt)
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"MF6 failed in {ws}"
    ws = Path(ws)
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    c = u.get_data(totim=u.get_times()[-1])
    assert abs(u.get_times()[-1] - (T_PRE + T_OP) * YEAR) < 1e-3
    prod = g["prod"]
    qw = np.array([r["q"] for r in prod])
    cw = np.array([c[r["cellid"]] for r in prod])
    lst = (ws / "gwf.lst").read_text()
    pdis = [abs(float(v)) for v in re.findall(r"PERCENT DISCREPANCY =\s+([-\d.E+]+)", lst)]
    nstep = len(re.findall(r"start timestep", (ws / "mfsim.lst").read_text())) or None
    h = flopy.utils.HeadFile(str(ws / "gwf.hds")).get_data()
    res = {"q_afy": q_afy, "toe_2050_ft": toe(c[-1, 0], g["xc"]), "tds_wells_2050_mgL": float((qw * cw).sum() / qw.sum()),
           "tds_wells_plain_mean_mgL": float(cw.mean()), "flow_max_pct_discrepancy": max(pdis),
           "head_min_ft": float(h.min()), "head_max_ft": float(h.max()), "mf6_seconds": round(time.time() - t0, 1)}
    try:
        tl = (ws / "mfsim.lst").read_text()
        res["time_steps"] = len(re.findall(r"Solution 1 summary|SUMMARY INFORMATION FOR TIME STEP", tl)) or None
    except Exception:
        pass
    shutil.rmtree(ws, ignore_errors=True)
    return res


def workflow(ws, tds_key="tds_wells_2050_mgL", **opt):
    """No-barrier run, full-capacity run, then bisection on the injection rate (multiples of Q_STEP) for the smallest
    rate that keeps the toe at or seaward of X_HOLD on 1 January 2050 (the toe retreats monotonically with the rate)."""
    ws = Path(ws)
    log = []
    r0 = run(ws / "q0", 0.0, **opt)
    log.append(r0)
    qmax = read_barrier()["qmax"]
    lo, hi = 0, int(round(qmax / Q_STEP))            # lo: toe inland of the line, hi: toe held
    r_hi = run(ws / "qhi", hi * Q_STEP, **opt)
    log.append(r_hi)
    ans = {"toe_2050_no_barrier_ft": r0["toe_2050_ft"], "tds_wells_2050_full_capacity_mgL": r_hi[tds_key]}
    if not (r_hi["toe_2050_ft"] <= X_HOLD):          # even the full capacity does not hold the toe
        ans["min_injection_afy"] = float("nan")
    elif r0["toe_2050_ft"] <= X_HOLD:                 # no barrier needed (only in wrong setups)
        ans["min_injection_afy"] = 0.0
    else:
        while hi - lo > 1:
            mid = (lo + hi) // 2
            r = run(ws / "trial", mid * Q_STEP, **opt)
            log.append(r)
            if r["toe_2050_ft"] <= X_HOLD:
                hi = mid
            else:
                lo = mid
        ans["min_injection_afy"] = hi * Q_STEP
    shutil.rmtree(ws, ignore_errors=True)
    return ans, log


if __name__ == "__main__":
    t0 = time.time()
    ans, log = workflow(HERE / "run")
    ans = {k: round(v, 3) for k, v in ans.items()}
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    (HERE / "run_summary.json").write_text(json.dumps({"answer": ans, "runs": log, "workflow_seconds": round(time.time() - t0, 1)}, indent=1))
    print(json.dumps(ans), round(time.time() - t0, 1))
    for r in log:
        print(r)
