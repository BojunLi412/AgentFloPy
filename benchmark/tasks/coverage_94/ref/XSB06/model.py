"""XSB06 reference: compaction by layer, rebound after the wellfield shutdown and the (unreachable) return to 50 mm.

Effective-stress CSUB with compression indices, delay beds that start with the pore pressure of an earlier state,
pumping record as a time series.  Units: metres, days.  Reads ../../inputs/XSB06/pumping_record.csv, writes answer.json.
Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
"""
import json, os, re, shutil, sys, time
import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
INPUTS = os.path.abspath(os.path.join(HERE, "..", "..", "inputs", "XSB06"))

# ---- numbers stated in the request -------------------------------------------------------------------------------
NROW, NCOL, DX = 28, 36, 200.0                    # 5.6 km (N-S) x 7.2 km (E-W)
TOP, BOTM = 8.0, [-12.0, -22.0, -72.0]            # m above sea level
K1, KV1, SY1 = 25.0, 2.5, 0.20
K2, KV2 = 1.0e-3, 2.0e-4                          # soft clay
K3, KV3 = 3.0, 0.3
H_RIVER, H_CANAL = 4.0, 3.0                       # fixed heads in layer 1: river in column 1, canal in column 36
H_EAST, C_EAST = 5.0, 20.0                        # general head, layer 3, column 36: head (m), conductance (m2/d per cell)
RECH = 1.2e-4
WELLS = {"pw1": (10, 14), "pw2": (14, 20), "pw3": (17, 15)}   # row, col (1-based), layer 3
SITE = (13, 17)
GAMMA_MOIST, GAMMA_SAT, GAMMA_W = 16.5, 18.6, 9.81           # kN/m3
E0_SAND1 = 0.55
CC_L2, CR_L2, E0_L2, OC_MARGIN_KPA = 0.30, 0.03, 1.10, 20.0  # soft clay of layer 2 (no delay, whole thickness)
CR_SAND3, E0_SAND3 = 0.004, 0.55
N_BEDS, B_BED, KV_BED, CC_BED, CR_BED, E0_BED = 2, 6.0, 3.0e-6, 0.20, 0.02, 0.85   # clay beds of layer 3 (delay)
PRE_FACTOR = 0.40                                 # the beds still hold the pore pressure of the steady state with 40 % of the 2000 rates
YEAR0, YEAR_LAST_RECORD, YEAR_OFF, YEAR_END = 2000, 2025, 2031, 2080
DPY = 365.25
LIMIT_UP_MM, LIMIT_BACK_MM = 100.0, 50.0
NSTP_PER_YEAR = 24
M3H_TO_M3D = 24.0


def porosity(e0):
    return e0 / (1.0 + e0)


def base_model(ws, nper_data, steady_only=False):
    shutil.rmtree(ws, ignore_errors=True)
    sim = flopy.mf6.MFSimulation(sim_name="xsb06", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(nper_data), perioddata=nper_data, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="xsb06", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=NROW, ncol=NCOL, delr=DX, delc=DX, top=TOP, botm=BOTM, length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=[K1, K2, K3], k33=[KV1, KV2, KV3])
    flopy.mf6.ModflowGwfic(gwf, strt=H_RIVER)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((0, r, 0), H_RIVER) for r in range(NROW)] + [((0, r, NCOL - 1), H_CANAL) for r in range(NROW)]})
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: [((2, r, NCOL - 1), H_EAST, C_EAST) for r in range(NROW)]})
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RECH)
    return sim, gwf


def steady_heads(ws, factor, rec, m3h_to_m3d=M3H_TO_M3D):
    """steady state with `factor` times the year-2000 rates"""
    sim, gwf = base_model(ws, [(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=1e-6, outer_maximum=200, inner_maximum=300,
                         linear_acceleration="bicgstab")
    r0 = rec.iloc[0]
    wel = [((2, WELLS[w][0] - 1, WELLS[w][1] - 1), -factor * float(r0[f"{w}_m3_per_h"]) * m3h_to_m3d) for w in WELLS]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: wel})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="xsb06.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    hf = flopy.utils.HeadFile(os.path.join(ws, "xsb06.hds")); h = hf.get_data(); hf.close()
    shutil.rmtree(ws, ignore_errors=True)
    return h


def build_and_run(ws, m3h_to_m3d=M3H_TO_M3D, sg="site", bed_start="relative_h0", bed_pcs="own_pressure", l2_pcs_sign=+1.0, theta_mode="porosity",
                  nstp=NSTP_PER_YEAR, ts_method="stepwise", year_end=YEAR_END, dvclose=1e-6, ndelaycells=None, csub_extra=None, newton=False, keep=False):
    rec = pd.read_csv(os.path.join(INPUTS, "pumping_record.csv"))
    assert list(rec["year"]) == list(range(YEAR0, YEAR_LAST_RECORD + 1))
    assert abs(NCOL * DX - 7200.0) < 1e-9 and abs(NROW * DX - 5600.0) < 1e-9          # 7.2 km x 5.6 km
    assert BOTM[0] - BOTM[1] == 10.0 and BOTM[1] - BOTM[2] == 50.0 and N_BEDS * B_BED < BOTM[1] - BOTM[2]
    t0 = time.time()
    h_2000 = steady_heads(ws + "_ss2000", 1.0, rec, m3h_to_m3d)
    h_pre = steady_heads(ws + "_sspre", PRE_FACTOR, rec, m3h_to_m3d)
    excess = h_pre[2] - h_2000[2]                       # pore-pressure head of the beds above the 2000 aquifer head (m), >= 0
    assert excess.min() >= 0.0
    nyears = year_end - YEAR0 + 1
    sim, gwf = base_model(ws, [(1.0, 1, 1.0)] + [(DPY, nstp, 1.0)] * nyears)
    flopy.mf6.ModflowIms(sim, print_option="summary", complexity="SIMPLE", outer_dvclose=dvclose, inner_dvclose=dvclose / 10.0, rcloserecord=1e-3,
                         outer_maximum=2000, inner_maximum=300, linear_acceleration="bicgstab")
    if newton:
        gwf.name_file.newtonoptions = "NEWTON"
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], ss=0.0, sy=SY1, steady_state={0: True}, transient={1: True})
    # pumping record as a time series (m3/h, positive); SFAC turns it into m3/d of withdrawal.  Simulation time = 1 d (steady period) + days since 1 Jan 2000.
    wel = flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [((2, WELLS[w][0] - 1, WELLS[w][1] - 1), w) for w in WELLS]})
    ts = [(0.0,) + tuple(float(rec.iloc[0][f"{w}_m3_per_h"]) for w in WELLS)]
    for y in range(YEAR0, year_end + 1):
        if y <= YEAR_LAST_RECORD:
            q = tuple(float(rec.loc[rec["year"] == y, f"{w}_m3_per_h"].iloc[0]) for w in WELLS)
        elif y < YEAR_OFF:
            q = tuple(float(rec.iloc[-1][f"{w}_m3_per_h"]) for w in WELLS)      # 2026-2030: rates of 2025
        else:
            q = (0.0, 0.0, 0.0)                                                 # shut down from 1 Jan 2031
        ts.append((1.0 + (y - YEAR0) * DPY,) + q)
    ts.append((1.0 + nyears * DPY + 1.0, 0.0, 0.0, 0.0))
    if ts_method == "stepwise":
        ts[0] = (0.0,) + ts[1][1:]
    wel.ts.initialize(filename="xsb06.wel.ts", timeseries=ts, time_series_namerecord=list(WELLS), interpolation_methodrecord=[ts_method] * 3,
                      sfacrecord=[-m3h_to_m3d] * 3)
    # CSUB: effective stress (default), compression indices
    sgm, sgs = (GAMMA_MOIST / GAMMA_W, GAMMA_SAT / GAMMA_W) if sg == "site" else (None, None)
    th = (lambda e: porosity(e)) if theta_mode == "porosity" else (lambda e: e)     # trap: void ratio entered as THETA
    pcs_l2 = l2_pcs_sign * OC_MARGIN_KPA / GAMMA_W
    pk, n = [], 0
    for r in range(NROW):
        for c in range(NCOL):
            pk.append((n, (1, r, c), "nodelay", pcs_l2, (BOTM[0] - BOTM[1]) - 1.0e-6, 1.0, CC_L2, CR_L2, th(E0_L2), 999.0, 999.0)); n += 1
    for r in range(NROW):
        for c in range(NCOL):
            ex = float(excess[r, c])
            if bed_start == "relative_h0":
                h0 = ex
            elif bed_start == "absolute_h0":            # trap: absolute bed head with SPECIFIED_INITIAL_DELAY_HEAD (ignored by MF6)
                h0 = float(h_pre[2, r, c])
            else:
                h0 = 0.0
            pc = -ex if bed_pcs == "own_pressure" else 0.0   # trap "cell_stress": PCS0 = 0 puts the preconsolidation stress at the cell stress
            pk.append((n, (2, r, c), "delay", pc, B_BED, float(N_BEDS), CC_BED, CR_BED, th(E0_BED), KV_BED, h0)); n += 1
    sr, sc = SITE[0] - 1, SITE[1] - 1
    obs = [(f"c{k + 1}", "compaction-cell", (k, sr, sc)) for k in range(3)] + [(f"ci{k + 1}", "inelastic-compaction-cell", (k, sr, sc)) for k in (1, 2)] + \
          [(f"es{k + 1}", "estress-cell", (k, sr, sc)) for k in range(3)] + [("dh1", "delay-head", (NROW * NCOL + sr * NCOL + sc,), (0,)),
                                                                           ("dh10", "delay-head", (NROW * NCOL + sr * NCOL + sc,), (9,))]
    ckw = dict(csub_extra or {})
    if bed_start == "absolute_h0":
        ckw["specified_initial_delay_head"] = True
    flopy.mf6.ModflowGwfcsub(gwf, compression_indices=True, ndelaycells=ndelaycells, ninterbeds=len(pk), sgm=sgm, sgs=sgs,
                             cg_ske_cr=[0.0, 0.0, CR_SAND3], cg_theta=[th(E0_SAND1), th(E0_L2), th(E0_SAND3)], packagedata=pk,
                             observations={"xsb06.csub.obs.csv": obs}, **ckw)
    flopy.mf6.ModflowUtlobs(gwf, continuous={"xsb06.head.obs.csv": [(f"h{k + 1}", "head", (k, sr, sc)) for k in range(3)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="xsb06.hds", saverecord=[("HEAD", "LAST")], printrecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    rt = time.time() - t0
    lsttxt = open(os.path.join(ws, "mfsim.lst")).read()
    assert ok, "MF6 failed: " + lsttxt[-600:]
    co = pd.read_csv(os.path.join(ws, "xsb06.csub.obs.csv"))
    ho = pd.read_csv(os.path.join(ws, "xsb06.head.obs.csv"))
    t = co["time"].values[1:] - 1.0                                   # days since 1 Jan 2000 (row 0 is the steady-state period)
    tt = np.concatenate([[0.0], t])
    c = {k: np.concatenate([[0.0], co[f"C{k}"].values[1:]]) * 1000.0 for k in (1, 2, 3)}
    tot = c[1] + c[2] + c[3]
    at = lambda year_end_of: int(np.argmin(np.abs(tt - (year_end_of - YEAR0 + 1) * DPY)))
    i25, ioff, iend = at(2025), at(YEAR_OFF - 1), len(tt) - 1
    assert abs(tt[i25] - 26 * DPY) < 1e-5 and abs(tt[ioff] - 31 * DPY) < 1e-5
    idx = np.where(tot >= LIMIT_UP_MM)[0]
    t_up = None
    if len(idx):
        i = idx[0]
        t_up = float(tt[i - 1] + (LIMIT_UP_MM - tot[i - 1]) / (tot[i] - tot[i - 1]) * (tt[i] - tt[i - 1]))
    after = np.where((tt > tt[ioff]) & (tot <= LIMIT_BACK_MM))[0]
    t_back = None if not len(after) else float(tt[after[0]] - tt[ioff])
    imax = int(np.argmax(tot))
    lst = flopy.utils.Mf6ListBudget(os.path.join(ws, "xsb06.lst"))
    disc = float(np.abs(lst.get_incremental()["PERCENT_DISCREPANCY"]).max())
    hds = flopy.utils.HeadFile(os.path.join(ws, "xsb06.hds")); hl = hds.get_data(totim=hds.get_times()[-1]); hds.close()
    its = [int(x) for x in re.findall(r"(\d+) CALLS TO NUMERICAL SOLUTION", lsttxt)]
    res = {"compaction_l2_2025_mm": float(c[2][i25]), "compaction_l3_2025_mm": float(c[3][i25]), "days_to_100mm": t_up,
           "subsidence_end_mm": float(tot[iend]), "days_after_shutdown_back_to_50mm": t_back,
           "max_subsidence_mm": float(tot[imax]), "year_of_max": float(YEAR0 + tt[imax] / DPY), "subsidence_at_shutdown_mm": float(tot[ioff]),
           "min_subsidence_after_shutdown_mm": float(tot[ioff:].min()), "compaction_l1_end_mm": float(c[1][iend]),
           "inelastic_l2_l3_end_mm": [float(co["CI2"].iloc[-1] * 1000.0), float(co["CI3"].iloc[-1] * 1000.0)],
           "excess_at_site_m": float(excess[sr, sc]), "h_2000_site": [float(h_2000[k, sr, sc]) for k in range(3)], "h_pre_site_l3": float(h_pre[2, sr, sc]),
           "delay_head_first_step": [float(co["DH1"].iloc[1]), float(co["DH10"].iloc[1])],
           "heads_site_2025": [float(ho[f"H{k}"].iloc[i25]) for k in (1, 2, 3)], "heads_site_end": [float(ho[f"H{k}"].iloc[-1]) for k in (1, 2, 3)],
           "min_head3_site": float(ho["H3"].min()), "min_head_l3_field_end": float(hl[2].min()), "max_head1_field_end": float(hl[0].max()),
           "es_site_2000": [float(co[f"ES{k}"].iloc[0]) for k in (1, 2, 3)],
           "max_abs_pct_discrepancy": disc, "outer_iterations_max_mean": [max(its), float(np.mean(its))], "runtime_s": rt,
           "_t": tt.tolist(), "_tot": tot.tolist(), "_c2": c[2].tolist(), "_c3": c[3].tolist(), "_h": {k: ho[f"H{k}"].tolist() for k in (1, 2, 3)},
           "_es": {k: co[f"ES{k}"].tolist() for k in (1, 2, 3)}}
    if not keep:
        for f in os.listdir(ws):
            if f.endswith((".hds", ".cbc", ".bin", ".grb")):
                os.remove(os.path.join(ws, f))
    return res


KEYS = ["compaction_l2_2025_mm", "compaction_l3_2025_mm", "days_to_100mm", "residual_subsidence_2080_mm", "days_after_shutdown_back_to_50mm"]


def to_answer(res):
    return {"compaction_l2_2025_mm": res["compaction_l2_2025_mm"], "compaction_l3_2025_mm": res["compaction_l3_2025_mm"], "days_to_100mm": res["days_to_100mm"],
            "residual_subsidence_2080_mm": res["subsidence_end_mm"], "days_after_shutdown_back_to_50mm": res["days_after_shutdown_back_to_50mm"]}


if __name__ == "__main__":
    t0 = time.time()
    res = build_and_run(os.path.join(HERE, "run_ref"))
    a = to_answer(res)
    ans = {k: (None if a[k] is None else round(float(a[k]), 3)) for k in KEYS}
    ans["verified"] = True
    ans["issues"] = ["The subsidence at the site never falls back to 50 mm: after the shutdown only the elastic part rebounds; at the end of 2080 it is "
                     "still %.0f mm (inelastic compaction is permanent), so no such time exists" % res["subsidence_end_mm"]]
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if not k.startswith("_")}, indent=1))
    print(ans, "wall time %.1f s" % (time.time() - t0))
