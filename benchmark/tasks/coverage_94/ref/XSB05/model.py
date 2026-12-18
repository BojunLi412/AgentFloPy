"""XSB05 reference: subsidence at the Elm Street extensometer under three pumping scenarios, 2026-2045.

Loads the handed-over basin model (inputs/XSB05/model), sets the site specific gravities, applies each scenario and
compares.  Units: feet, days.  Writes answer.json next to this file.
Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
"""
import json, os, shutil, sys, time
import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
INPUTS = os.path.abspath(os.path.join(HERE, "..", "..", "inputs", "XSB05"))

# ---- numbers stated in the request -------------------------------------------------------------------------------
EXTENSOMETER = (6275650.0, 2197900.0)          # easting, northing (ft)
GAMMA_MOIST_PCF, GAMMA_SAT_PCF, GAMMA_W_PCF = 118.0, 131.0, 62.4
AFY_TO_CFD = 43560.0 / 365.25                  # 1 acre-ft/yr = 119.26 ft3/d
DPY = 365.25
YEAR0 = 2015                                   # period 1 = steady state of 2015; period 1 + n = year 2015 + n
SHUTDOWN_YEAR = 2031                           # scenario C: M-1 off from 1 Jan 2031
SHUT_WELL = "M-1"
MW7 = (6271780.0, 2208380.0)                   # shallow monitoring well (layer 1)
T_2025, T_2045 = 1.0 + 10 * DPY, 1.0 + 30 * DPY


def read_replacement_wells(correct=True):
    w = pd.read_csv(os.path.join(INPUTS, "replacement_wells.csv"))
    out = []
    for _, r in w.iterrows():
        x, y = float(r["easting_ft"]), float(r["northing_ft"])
        if correct and x < 5.0e6 < y:           # easting and northing transposed (R-2): the point is far outside the model
            x, y = y, x
        out.append((r["well"], x, y, int(r["layer"]), float(r["rate_acre_ft_per_yr"])))
    return out


def run_scenario(ws, scenario="A", sgm_sgs="site", fix_r2=True, m3_mode="rate0", afy_to_cfd=AFY_TO_CFD, keep=False, nstp=None, dvclose=None, newton=False,
                 restore=True, repl_mode="second_package"):
    shutil.rmtree(ws, ignore_errors=True)
    sim = flopy.mf6.MFSimulation.load(sim_ws=os.path.join(INPUTS, "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(ws)
    gwf = sim.get_model()
    mg = gwf.modelgrid
    idom = gwf.dis.idomain.array
    nper = sim.tdis.nper.get_data()
    assert nper == 31
    per = lambda year: year - YEAR0              # zero-based stress-period index of a calendar year
    if nstp:                                     # verification only: other number of time steps per year
        sim.tdis.perioddata = [(1.0, 1, 1.0)] + [(DPY, nstp, 1.0)] * (nper - 1)
    if dvclose:
        ims = sim.get_package("ims"); ims.outer_dvclose = dvclose; ims.inner_dvclose = dvclose / 10.0; ims.rcloserecord = 1e-3
    if newton:
        gwf.name_file.newtonoptions = "NEWTON"
    # --- site specific gravities instead of the CSUB defaults (1.7 and 2.0)
    csub = gwf.csub
    if sgm_sgs == "site":
        csub.sgm = GAMMA_MOIST_PCF / GAMMA_W_PCF
        csub.sgs = GAMMA_SAT_PCF / GAMMA_W_PCF
    er, ec = (int(v) for v in mg.intersect(*EXTENSOMETER))
    assert idom[0, er, ec] == 1
    csub.obs.initialize(filename="basin.csub.obs", continuous={"basin.csub.obs.csv": [(f"c{k + 1}", "compaction-cell", (k, er, ec)) for k in range(3)] +
                                                                    [(f"es{k + 1}", "estress-cell", (k, er, ec)) for k in range(3)] +
                                                                    [(f"gs{k + 1}", "gstress-cell", (k, er, ec)) for k in range(3)]})
    mr, mc = (int(v) for v in mg.intersect(*MW7))
    assert idom[0, mr, mc] == 1
    flopy.mf6.ModflowUtlobs(gwf, continuous={"basin.head.obs.csv": [(f"h{k + 1}", "head", (k, er, ec)) for k in range(3)] + [("mw7", "head", (0, mr, mc))]})
    if scenario == "B":                          # drought 2029-2036
        sc = pd.read_csv(os.path.join(INPUTS, "scenario_B.csv"))
        rch0 = gwf.rcha.recharge.get_data()[0]
        wel0 = gwf.wel.stress_period_data.get_data()[0]
        rch, wel = {0: rch0}, {0: [(tuple(c), float(q)) for c, q in zip(wel0["cellid"], wel0["q"])]}
        for _, r in sc.iterrows():
            p = per(int(r["year"]))
            if not restore and float(r["recharge_factor"]) == 1.0 and float(r["irrigation_pumping_factor"]) == 1.0:
                continue                         # trap: blocks written for the drought years only; the last one then persists to 2045
            rch[p] = rch0 * float(r["recharge_factor"])
            wel[p] = [(tuple(c), float(q) * float(r["irrigation_pumping_factor"])) for c, q in zip(wel0["cellid"], wel0["q"])]
        gwf.rcha.recharge = rch
        gwf.wel.stress_period_data = wel
    if scenario == "C":                          # M-1 taken out of service (casing left open) and replaced by the shallow wells R-1 and R-2
        maw = gwf.maw
        pd_ = maw.perioddata.get_data()
        names = [str(b).strip().upper() for b in maw.packagedata.get_data()["boundname"]]
        i3 = names.index(SHUT_WELL)
        new = {}
        for p in range(nper):
            rows = [(int(r[0]), str(r[1]), float(r[2])) for r in pd_[p]]
            if p >= per(SHUTDOWN_YEAR):
                if m3_mode == "rate0":
                    rows = [(w, s, (0.0 if w == i3 else q)) for (w, s, q) in rows]
                elif m3_mode == "omitted":       # trap: M-3 dropped from the blocks; MAW settings persist, the well keeps its 2030 rate
                    rows = [(w, s, q) for (w, s, q) in rows if w != i3]
                elif m3_mode == "inactive":      # variant: well sealed (no flow through the borehole)
                    rows = [(w, s, q) for (w, s, q) in rows if w != i3] + ([(i3, "status", "inactive")] if p == per(SHUTDOWN_YEAR) else [])
            new[p] = rows
        maw.perioddata = new
        rep = []
        for (nm, x, y, lay, afy) in read_replacement_wells(correct=fix_r2):
            try:
                r, c = (int(v) for v in mg.intersect(x, y))
            except Exception:
                continue                         # trap: a well outside the grid is silently left out
            assert idom[lay - 1, r, c] == 1
            rep.append(((lay - 1, r, c), -afy * afy_to_cfd))
        if repl_mode == "second_package":
            flopy.mf6.ModflowGwfwel(gwf, pname="wel_repl", filename="basin.wel_repl", stress_period_data={per(SHUTDOWN_YEAR): rep})
        else:                                    # trap: a new PERIOD block of the existing WEL file with the two new wells only
            wel0 = gwf.wel.stress_period_data.get_data()[0]
            gwf.wel.stress_period_data = {0: [(tuple(c), float(q)) for c, q in zip(wel0["cellid"], wel0["q"])], per(SHUTDOWN_YEAR): rep}
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    rt = time.time() - t0
    assert ok, "MF6 failed: " + open(os.path.join(ws, "mfsim.lst")).read()[-600:]
    co = pd.read_csv(os.path.join(ws, "basin.csub.obs.csv"))
    ho = pd.read_csv(os.path.join(ws, "basin.head.obs.csv"))
    t = co["time"].values
    i25, i45 = int(np.argmin(np.abs(t - T_2025))), int(np.argmin(np.abs(t - T_2045)))
    assert abs(t[i25] - T_2025) < 1e-5 and abs(t[i45] - T_2045) < 1e-5 and i45 == len(t) - 1
    c = {k: co[f"C{k}"].values for k in (1, 2, 3)}
    lst = flopy.utils.Mf6ListBudget(os.path.join(ws, "basin.lst"))
    inc = lst.get_incremental()
    disc = float(np.abs(inc["PERCENT_DISCREPANCY"]).max())
    rates_2045 = {nm: float(inc[nm][-1]) for nm in inc.dtype.names if nm.upper().startswith(("WEL", "MAW")) and nm.upper().endswith("_OUT")}
    hds = flopy.utils.HeadFile(os.path.join(ws, "basin.hds"))
    hl = hds.get_data(totim=hds.get_times()[-1]); hds.close()
    act = idom[0] == 1
    top, botm = gwf.dis.top.array, gwf.dis.botm.array
    res = {"ext_l23_2026_2045_ft": float((c[2][i45] + c[3][i45]) - (c[2][i25] + c[3][i25])),
           "ext_l3_2026_2045_ft": float(c[3][i45] - c[3][i25]), "ext_l2_2026_2045_ft": float(c[2][i45] - c[2][i25]),
           "ext_l1_2026_2045_ft": float(c[1][i45] - c[1][i25]),
           "ext_l23_since_2015_ft": float(c[2][i45] + c[3][i45]), "ext_all_layers_2026_2045_ft": float(sum(c[k][i45] - c[k][i25] for k in (1, 2, 3))),
           "heads_2015": [float(ho[f"H{k}"].iloc[0]) for k in (1, 2, 3)], "heads_2025": [float(ho[f"H{k}"].iloc[i25]) for k in (1, 2, 3)],
           "heads_2045": [float(ho[f"H{k}"].iloc[i45]) for k in (1, 2, 3)], "min_head1_series": float(ho["H1"].min()),
           "mw7_head_2045_ft": float(ho["MW7"].iloc[i45]), "mw7_head_2025_ft": float(ho["MW7"].iloc[i25]), "mw7_cell_row_col": [mr + 1, mc + 1],
           "replacement_cells": [[int(x) + 1 for x in cid] for cid, _ in rep] if scenario == "C" else None,
           "extensometer_cell_row_col": [er + 1, ec + 1], "max_abs_pct_discrepancy": disc, "pumping_rates_last_step_ft3_per_d": rates_2045,
           "_series": {"t": t.tolist(), **{f"c{k}": c[k].tolist() for k in (1, 2, 3)}, **{f"es{k}": co[f"ES{k}"].tolist() for k in (1, 2, 3)},
                       **{f"gs{k}": co[f"GS{k}"].tolist() for k in (1, 2, 3)}, **{f"h{k}": ho[f"H{k}"].tolist() for k in (1, 2, 3)}},
           "_geom": {"top": float(top[er, ec]), "botm": [float(botm[k, er, ec]) for k in range(3)]},
           "min_sat_thickness_l1_2045": float((hl[0] - botm[0])[act].min()), "max_head1_minus_top_2045": float((hl[0] - top)[act].max()),
           "min_head2_minus_top2_2045": float((hl[1] - botm[0])[act].min()), "runtime_s": rt}
    if not keep:
        for f in os.listdir(ws):
            if f.endswith((".hds", ".cbc", ".bin", ".grb")):
                os.remove(os.path.join(ws, f))
    return res


def answer(a, b, c):
    return {"subsidence_A_ft": a["ext_l23_2026_2045_ft"], "extra_subsidence_B_ft": b["ext_l23_2026_2045_ft"] - a["ext_l23_2026_2045_ft"],
            "change_subsidence_C_ft": c["ext_l23_2026_2045_ft"] - a["ext_l23_2026_2045_ft"],
            "watertable_change_C_ft": c["mw7_head_2045_ft"] - a["mw7_head_2045_ft"]}


KEYS = ["subsidence_A_ft", "extra_subsidence_B_ft", "change_subsidence_C_ft", "watertable_change_C_ft"]

if __name__ == "__main__":
    t0 = time.time()
    W = os.path.join(HERE, "run_ref")
    r = {s: run_scenario(os.path.join(W, s), s) for s in "ABC"}
    ans = {k: round(v, 5) for k, v in answer(r["A"], r["B"], r["C"]).items()}
    ans["verified"] = True
    ans["issues"] = ["replacement_wells.csv: easting and northing of R-2 are transposed (the point lies far outside the model); swapped back to easting 6270200 ft, northing 2209830 ft"]
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    json.dump({s: {k: v for k, v in r[s].items() if not k.startswith("_")} for s in "ABC"}, open(os.path.join(HERE, "reference_run.json"), "w"), indent=1)
    for s in "ABC":
        print(s, json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r[s].items() if not k.startswith("_")}))
    print(ans, "wall time %.1f s" % (time.time() - t0))
