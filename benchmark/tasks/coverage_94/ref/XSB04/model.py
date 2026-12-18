"""XSB04 reference: largest wellfield rate that keeps the canal check structures within their subsidence limit.

Loads the handed-over steady-state model (inputs/XSB04/model), turns it into a 30-year forecast with CSUB, adds the new
wellfield and searches the rate.  Units: metres, days.  Writes answer.json next to this file.
Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py        (about 3 minutes)
"""
import json, os, re, shutil, sys, time
import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
INPUTS = os.path.abspath(os.path.join(HERE, "..", "..", "inputs", "XSB04"))

# ---- numbers stated in the request -------------------------------------------------------------------------------
NEW_WELLS = {"NW-1": (406160.0, 5221140.0), "NW-2": (406890.0, 5220110.0), "NW-3": (406110.0, 5219130.0)}   # x, y ; layer 3
CHECKS = {"CS-1": (408140.0, 5221860.0), "CS-2": (408380.0, 5219890.0), "CS-3": (408110.0, 5218120.0)}
TOWN_WELL = (409620.0, 5218880.0)
DESIGN_MLD = 9.0                     # total of the three wells, ML/d, shared equally
LIMIT_MM = 60.0
YEARS, DPY = 30, 365.25
SSKE_L2, SSKV_L2, THETA_CLAY = 1.0e-5, 5.0e-4, 0.45          # confining clay (whole layer-2 thickness, no delay)
SSKE_SAND3, THETA_SAND = 3.0e-6, 0.30
KV_BED, SSKE_BED, SSKV_BED = 1.0e-6, 8.0e-6, 8.0e-4          # clay beds of layer 3 (delay)
BETA, GAMMAW = 4.6512e-10, 9806.65
NSTP_PER_YEAR = 12
ML_TO_M3 = 1000.0


def run_case(ws, q_mld=DESIGN_MLD, ml_to_m3=ML_TO_M3, l1_iconvert=1, ims="tight", wel_mode="second_package", thick_mode="per_bed",
             steady_first=True, head_based=True, nstp=NSTP_PER_YEAR, pcs0=0.0, keep=False, csub_extra=None, newton=False, beta=BETA,
             ndelaycells=None, l2_mode="thick", dvclose=1e-5):
    shutil.rmtree(ws, ignore_errors=True)
    sim = flopy.mf6.MFSimulation.load(sim_ws=os.path.join(INPUTS, "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(ws)
    gwf = sim.get_model()
    dis = gwf.dis
    nlay, nrow, ncol = dis.nlay.get_data(), dis.nrow.get_data(), dis.ncol.get_data()
    top, botm = dis.top.array, dis.botm.array
    mg = gwf.modelgrid
    cell = lambda xy: tuple(int(v) for v in mg.intersect(xy[0], xy[1]))
    # --- time: steady state (2025 conditions) then 30 years
    if steady_first:
        sim.tdis.nper = YEARS + 1
        sim.tdis.perioddata = [(1.0, 1, 1.0)] + [(DPY, nstp, 1.0)] * YEARS
        sto_per = dict(steady_state={0: True}, transient={1: True})
        p0 = 1
    else:           # trap: every period transient, starting from the handed-over starting heads
        sim.tdis.nper = YEARS + 1
        sim.tdis.perioddata = [(1.0, 1, 1.0)] + [(DPY, nstp, 1.0)] * YEARS
        sto_per = dict(transient={0: True})
        p0 = 1
    # --- storage: SS must be zero with CSUB; layer 1 is the water-table aquifer (SY of the model, ICONVERT 1)
    sy = gwf.sto.sy.array
    gwf.remove_package("sto")
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[l1_iconvert, 0, 0], ss=0.0, sy=sy, **sto_per)
    # --- solver
    if ims == "tight":
        sim.remove_package("ims")
        flopy.mf6.ModflowIms(sim, print_option="summary", complexity="SIMPLE", outer_dvclose=dvclose, inner_dvclose=dvclose / 10.0, rcloserecord=1e-2,
                             outer_maximum=1000, inner_maximum=300, linear_acceleration="bicgstab")
        sim.register_ims_package(sim.get_package("ims"), [gwf.name])
    # --- new wellfield
    q = -q_mld * ml_to_m3 / len(NEW_WELLS)
    new = [((2,) + cell(xy), q) for xy in NEW_WELLS.values()]
    if wel_mode == "second_package":
        flopy.mf6.ModflowGwfwel(gwf, pname="wel_new", filename="district.wel_new", stress_period_data={p0: new})
    else:           # trap: a PERIOD 2 block with the new wells only in the existing WEL file replaces the existing wells
        old = gwf.get_package("wel").stress_period_data.get_data()[0]
        gwf.remove_package("wel")
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [(tuple(c), float(v)) for c, v in zip(old["cellid"], old["q"])], p0: new})
    # --- CSUB
    beds = pd.read_csv(os.path.join(INPUTS, "clay_beds.csv"))
    assert len(beds) == nrow * ncol
    pk, n = [], 0
    for r in range(nrow):
        for c in range(ncol):
            # whole layer-2 thickness; 1e-6 m is taken off because MF6 rejects a THICK that exceeds the cell thickness by roundoff
            pk.append((n, (1, r, c), "nodelay", pcs0, float(botm[0, r, c] - botm[1, r, c]) - 1.0e-6, 1.0, SSKV_L2, SSKE_L2, THETA_CLAY, 999.0, 999.0)); n += 1
    for _, b in beds.iterrows():
        r, c, nb, tot = int(b["row"]) - 1, int(b["col"]) - 1, float(b["n_beds"]), float(b["total_clay_m"])
        thick = tot / nb if thick_mode == "per_bed" else tot
        pk.append((n, (2, r, c), "delay", pcs0, thick, nb, SSKV_BED, SSKE_BED, THETA_CLAY, KV_BED, 0.0)); n += 1
    pts = dict(CHECKS); pts["TW"] = TOWN_WELL
    cobs = [(f"{nm}_L{k + 1}".replace("-", ""), "compaction-cell", (k,) + cell(xy)) for nm, xy in CHECKS.items() for k in range(nlay)]
    flopy.mf6.ModflowGwfcsub(gwf, head_based=True if head_based else None, initial_preconsolidation_head=None if head_based else True,
                             gammaw=GAMMAW, beta=beta, ndelaycells=ndelaycells, ninterbeds=len(pk), cg_ske_cr=[0.0, 0.0, SSKE_SAND3], **(csub_extra or {}),
                             cg_theta=[THETA_SAND, THETA_CLAY, THETA_SAND], packagedata=pk, observations={"district.csub.obs.csv": cobs},
                             zdisplacement_filerecord="district.zdis.bin")
    hobs = [(f"{nm}_L{k + 1}".replace("-", ""), "head", (k,) + cell(xy)) for nm, xy in pts.items() for k in range(nlay)]
    flopy.mf6.ModflowUtlobs(gwf, continuous={"district.head.obs.csv": hobs})
    if newton:
        gwf.name_file.newtonoptions = "NEWTON"
    gwf.oc.saverecord = [("HEAD", "LAST")]
    gwf.oc.printrecord = [("BUDGET", "LAST")]
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    rt = time.time() - t0
    lsttxt = open(os.path.join(ws, "mfsim.lst")).read()
    assert ok, "MF6 failed: " + lsttxt[-600:]
    co = pd.read_csv(os.path.join(ws, "district.csub.obs.csv"))
    ho = pd.read_csv(os.path.join(ws, "district.head.obs.csv"))
    assert abs(co["time"].iloc[-1] - (1.0 + YEARS * DPY)) < 1e-5
    sub = {nm: float(sum(co[f"{nm}_L{k + 1}".replace("-", "").upper()].iloc[-1] for k in range(nlay)) * 1000.0) for nm in CHECKS}
    by_layer = {nm: [float(co[f"{nm}_L{k + 1}".replace("-", "").upper()].iloc[-1] * 1000.0) for k in range(nlay)] for nm in CHECKS}
    z = flopy.utils.HeadFile(os.path.join(ws, "district.zdis.bin"), text="CSUB-ZDISPLACE")
    zl = z.get_data(totim=z.get_times()[-1]); z.close()
    for nm, xy in CHECKS.items():           # layer-1 z-displacement = sum of the compaction of the column
        assert abs(zl[(0,) + cell(xy)] * 1000.0 - sub[nm]) < 1e-6
    # time series of the largest check-structure subsidence and the time at which it first reaches the limit
    tt = np.concatenate([[0.0], co["time"].values[1:] - 1.0])                       # days since the start of the new pumping
    ser = np.max([sum(co[f"{nm}_L{k + 1}".replace("-", "").upper()].values for k in range(nlay)) * 1000.0 for nm in CHECKS], axis=0)
    ser[0] = 0.0                                                                     # row of the steady-state period
    idx = np.where(ser >= LIMIT_MM)[0]
    t_lim = None
    if len(idx):
        i = idx[0]
        t_lim = float(tt[i - 1] + (LIMIT_MM - ser[i - 1]) / (ser[i] - ser[i - 1]) * (tt[i] - tt[i - 1])) / DPY
    lst = flopy.utils.Mf6ListBudget(os.path.join(ws, "district.lst"))
    inc, cum = lst.get_incremental(), lst.get_cumulative()
    hds = flopy.utils.HeadFile(os.path.join(ws, "district.hds"))
    hl = hds.get_data(totim=hds.get_times()[-1]); hds.close()
    its = [int(x) for x in re.findall(r"(\d+) CALLS TO NUMERICAL SOLUTION", lsttxt)]
    res = {"subsidence_mm": sub, "max_subsidence_mm": max(sub.values()), "years_to_limit": t_lim, "by_layer_mm": by_layer,
           "max_subsidence_10yr_mm": float(np.interp(10 * DPY, tt, ser)),
           "drawdown_town_m": float(ho["TW_L3"].iloc[0] - ho["TW_L3"].iloc[-1]),
           "head0_town": float(ho["TW_L3"].iloc[0]),
           "cells": {nm: [int(v) + 1 for v in cell(xy)] for nm, xy in {**NEW_WELLS, **pts}.items()},
           "max_abs_pct_discrepancy": float(np.abs(inc["PERCENT_DISCREPANCY"]).max()),
           "min_sat_thickness_l1": float((hl[0] - botm[0]).min()), "min_head3_minus_top3": float((hl[2] - botm[1]).min()),
           "max_head1_minus_top": float((hl[0] - top).max()),
           "outer_iterations_max_mean": [max(its), float(np.mean(its))], "runtime_s": rt,
           "_zdisp_volume_m3": float(zl[0].sum() * 250.0 * 250.0),
           "_cum_csub": {nm: float(cum[nm][-1]) for nm in cum.dtype.names if "CSUB" in nm.upper()},
           "_t": tt.tolist(),
           "_cs": {nm: {"cell": list(cell(xy)), "l2_thick": float(botm[0][cell(xy)] - botm[1][cell(xy)]), "l3_thick": float(botm[1][cell(xy)] - botm[2][cell(xy)]),
                        "h2": ho[f"{nm}_L2".replace("-", "").upper()].tolist(), "h3": ho[f"{nm}_L3".replace("-", "").upper()].tolist(),
                        "sub_mm": [0.0] + (sum(co[f"{nm}_L{k + 1}".replace("-", "").upper()].values for k in range(nlay)) * 1000.0)[1:].tolist(),
                        "l2_mm": float(co[f"{nm}_L2".replace("-", "").upper()].iloc[-1] * 1000.0), "l3_mm": float(co[f"{nm}_L3".replace("-", "").upper()].iloc[-1] * 1000.0)}
                   for nm, xy in CHECKS.items()}}
    if not keep:
        for f in os.listdir(ws):
            if f.endswith((".hds", ".cbc", ".bin", ".grb")):
                os.remove(os.path.join(ws, f))
    return res


def search_rate(ws, lo=0.0, hi=DESIGN_MLD, tol_mld=0.005, log=None, **kw):
    """Largest total rate with max check-structure subsidence <= LIMIT_MM (monotone response): bracketing false position."""
    f = lambda q: run_case(ws, q_mld=q, **kw)["max_subsidence_mm"] - LIMIT_MM
    flo, fhi = f(lo), f(hi)
    hist = [(lo, flo + LIMIT_MM), (hi, fhi + LIMIT_MM)]
    if fhi <= 0:
        return hi, hist
    assert flo < 0
    side = 0
    for _ in range(30):
        q = hi - fhi * (hi - lo) / (fhi - flo)
        fq = f(q); hist.append((q, fq + LIMIT_MM))
        if log: log(q, fq + LIMIT_MM)
        if abs(fq) < 0.02 or hi - lo < tol_mld:
            break
        if fq > 0:
            hi, fhi = q, fq
            if side == 1: flo *= 0.5
            side = 1
        else:
            lo, flo = q, fq
            if side == -1: fhi *= 0.5
            side = -1
    return q, hist


KEYS = ["subsidence_design_mm", "years_to_limit_design", "max_rate_ML_per_d", "drawdown_town_design_m"]

if __name__ == "__main__":
    t0 = time.time()
    W = os.path.join(HERE, "run_ref")
    d = run_case(os.path.join(W, "design"))
    d = {k: v for k, v in d.items() if not k.startswith("_")}
    print(json.dumps(d, indent=1))
    qmax, hist = search_rate(os.path.join(W, "search"), log=lambda q, s: print("  rate %.4f ML/d -> %.3f mm" % (q, s), flush=True))
    ans = {"subsidence_design_mm": round(d["max_subsidence_mm"], 3), "years_to_limit_design": round(d["years_to_limit"], 4), "max_rate_ML_per_d": round(qmax, 3),
           "drawdown_town_design_m": round(d["drawdown_town_m"], 4), "verified": True, "issues": []}
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    json.dump({"search_history_rate_MLd_vs_max_subsidence_mm": hist, "design": d, "wall_time_s": time.time() - t0},
              open(os.path.join(HERE, "reference_run.json"), "w"), indent=1)
    print(ans, "wall time %.1f s" % (time.time() - t0))
