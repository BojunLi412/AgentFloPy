"""MSB01 reference: subsidence at a hospital between two new production wells (no-delay interbeds, head-based CSUB).

Units: metres, days.  Writes answer.json next to this file.
Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
"""
import json, os, shutil, sys, time
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

# ---- numbers stated in the request -------------------------------------------------------------------------------
NROW, NCOL, DX = 30, 40, 300.0                 # 9 km (N-S) x 12 km (E-W)
TOP, BOTM = 45.0, [15.0, 5.0, -55.0]           # m above datum
K_L1, KV_L1, SY_L1 = 6.0, 0.6, 0.15            # water-table aquifer
K_L2, KV_L2 = 1.0e-3, 4.0e-5                   # confining clay
K_L3_CHANNEL, K_L3_OTHER = 9.0, 2.5           # confined aquifer; channel = columns 15..24
CHANNEL_COLS = (15, 24)                        # 1-based, inclusive
H_WEST, H_EAST = 40.0, 33.0                    # constant heads in layer 1 only: west edge and east edge
RECH = 6.0e-5                                  # m/d
WELLS = [(12, 17, 38.0), (19, 22, 26.0)]       # (row, col, L/s) in layer 3, 1-based
HOSP = (15, 20)                                # row, col (1-based)
T_PUMP, T_REC = 12 * 365.25, 8 * 365.25        # days
NSTP_PUMP, NSTP_REC, TSMULT = 60, 40, 1.08
PRECON_OFFSET = 4.0                            # preconsolidation head is 4 m below the pre-development head
# skeletal storage
SSKE_CLAY3, SSKV_CLAY3, THETA_CLAY = 6.0e-6, 2.5e-4, 0.42   # interbeds in layer 3
B_IB_CHANNEL, B_IB_OTHER = 6.0, 15.0                        # aggregate interbed thickness in layer 3 (m)
SSKE_CLAY2, SSKV_CLAY2 = 8.0e-6, 4.0e-4                     # confining clay, whole layer-2 thickness
SSKE_SAND3, THETA_SAND = 3.0e-6, 0.28
BETA, GAMMAW = 4.6512e-10, 9806.65


def build_and_run(ws, lps_to_m3d=86.4, pcs0=-PRECON_OFFSET, l1_iconvert=1, l1_icelltype=1, refine=1, nstp_mult=1,
                  head_based=True, beta=BETA, start_transient=False, keep=False, newton=False,
                  uniform_steps=None):
    """Build, run, return dict of results. `refine` splits every cell refine x refine in plan."""
    shutil.rmtree(ws, ignore_errors=True)
    nrow, ncol, dx = NROW * refine, NCOL * refine, DX / refine
    sim = flopy.mf6.MFSimulation(sim_name="msb01", sim_ws=ws, exe_name=MF6)
    perioddata = [(1.0, 1, 1.0), (T_PUMP, NSTP_PUMP * nstp_mult, TSMULT ** (1.0 / nstp_mult)),
                  (T_REC, NSTP_REC * nstp_mult, TSMULT ** (1.0 / nstp_mult))]
    if uniform_steps:                                   # alternative layout: equal steps of about `uniform_steps` days
        perioddata = [(1.0, 1, 1.0), (T_PUMP, int(round(T_PUMP / uniform_steps)), 1.0), (T_REC, int(round(T_REC / uniform_steps)), 1.0)]
    flopy.mf6.ModflowTdis(sim, nper=3, perioddata=perioddata, time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=[1e-6, "strict"],
                         outer_maximum=200, inner_maximum=300, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="msb01", save_flows=True, newtonoptions="NEWTON" if newton else None)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOTM, length_units="meters")
    # column index (0-based, coarse) of each fine column
    cc = np.arange(ncol) // refine
    channel = (cc >= CHANNEL_COLS[0] - 1) & (cc <= CHANNEL_COLS[1] - 1)
    assert channel.sum() == 10 * refine                       # the channel is 10 columns = 3 km wide
    assert abs(nrow * dx - 9000.0) < 1e-6 and abs(ncol * dx - 12000.0) < 1e-6
    k3 = np.where(channel, K_L3_CHANNEL, K_L3_OTHER)[None, :].repeat(nrow, axis=0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[l1_icelltype, 0, 0],
                            k=[K_L1, K_L2, k3], k33=[KV_L1, KV_L2, k3 / 10.0])
    flopy.mf6.ModflowGwfic(gwf, strt=H_WEST)
    if start_transient:
        sto_kw = dict(transient={0: True})
    else:
        sto_kw = dict(steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[l1_iconvert, 0, 0], ss=0.0, sy=SY_L1, **sto_kw)
    chd = [((0, r, 0), H_WEST) for r in range(nrow)] + [((0, r, ncol - 1), H_EAST) for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: chd})
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RECH)
    wel = []
    for (r, c, lps) in WELLS:
        q = -lps * lps_to_m3d / refine ** 2
        for i in range(refine):
            for j in range(refine):
                wel.append(((2, (r - 1) * refine + i, (c - 1) * refine + j), q))
    assert abs(sum(w[1] for w in wel) + sum(w[2] for w in WELLS) * lps_to_m3d) < 1e-6
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: wel, 2: []})
    # CSUB: one no-delay interbed per cell in layers 2 and 3
    pk, n = [], 0
    for r in range(nrow):
        for c in range(ncol):
            pk.append((n, (1, r, c), "nodelay", pcs0, BOTM[0] - BOTM[1], 1.0, SSKV_CLAY2, SSKE_CLAY2, THETA_CLAY, 999.0, 999.0)); n += 1
            b = B_IB_CHANNEL if channel[c] else B_IB_OTHER
            pk.append((n, (2, r, c), "nodelay", pcs0, b, 1.0, SSKV_CLAY3, SSKE_CLAY3, THETA_CLAY, 999.0, 999.0)); n += 1
    hr, hc = (HOSP[0] - 1) * refine, (HOSP[1] - 1) * refine
    hosp_cells = [(hr + i, hc + j) for i in range(refine) for j in range(refine)]
    obs = {"msb01.csub.obs.csv": [(f"c{k + 1}_{i}", "compaction-cell", (k, r, c)) for k in range(3) for i, (r, c) in enumerate(hosp_cells)]}
    flopy.mf6.ModflowGwfcsub(gwf, head_based=True if head_based else None, gammaw=GAMMAW, beta=beta, ninterbeds=len(pk),
                             cg_ske_cr=[0.0, 0.0, SSKE_SAND3], cg_theta=[THETA_SAND, THETA_CLAY, THETA_SAND], packagedata=pk,
                             observations=obs, zdisplacement_filerecord="msb01.zdis.bin", compaction_filerecord="msb01.comp.bin",
                             save_flows=True)
    hobs = {"msb01.head.obs.csv": [(f"h{k + 1}_{i}", "head", (k, r, c)) for k in range(3) for i, (r, c) in enumerate(hosp_cells)]}
    flopy.mf6.ModflowUtlobs(gwf, continuous=hobs)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="msb01.hds", budget_filerecord="msb01.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    rt = time.time() - t0
    assert ok, "MF6 failed: " + open(os.path.join(ws, "mfsim.lst")).read()[-800:]
    import pandas as pd
    co = pd.read_csv(os.path.join(ws, "msb01.csub.obs.csv"))
    ho = pd.read_csv(os.path.join(ws, "msb01.head.obs.csv"))
    t = co["time"].values
    comp = {k: co[[c for c in co.columns if c.startswith(f"C{k}_")]].mean(axis=1).values for k in (1, 2, 3)}
    head = {k: ho[[c for c in ho.columns if c.startswith(f"H{k}_")]].mean(axis=1).values for k in (1, 2, 3)}
    i0 = 0                                            # end of steady-state period (t = 1 d)
    i1 = int(np.argmin(np.abs(t - (1.0 + T_PUMP))))   # end of pumping
    i2 = len(t) - 1                                   # end of recovery
    assert abs(t[i1] - (1.0 + T_PUMP)) < 1e-6 and abs(t[i2] - (1.0 + T_PUMP + T_REC)) < 1e-6
    tot = comp[1] + comp[2] + comp[3]
    # cross-check with the z-displacement file (layer 1 = sum of compaction of the whole column)
    z = flopy.utils.HeadFile(os.path.join(ws, "msb01.zdis.bin"), text="CSUB-ZDISPLACE")
    zl = z.get_data(totim=z.get_times()[-1])
    zh = np.mean([zl[0, r, c] for (r, c) in hosp_cells])
    assert abs(zh - tot[i2]) < 1e-9, (zh, tot[i2])
    res = {
        "subsidence_end_pumping_mm": 1000.0 * tot[i1],
        "residual_subsidence_mm": 1000.0 * tot[i2],
        "drawdown_l3_hospital_m": head[3][i0] - head[3][i1],
        "_layers_end_pumping_mm": [1000.0 * comp[k][i1] for k in (1, 2, 3)],
        "_layers_end_recovery_mm": [1000.0 * comp[k][i2] for k in (1, 2, 3)],
        "_heads_pre": [head[k][i0] for k in (1, 2, 3)], "_heads_end_pumping": [head[k][i1] for k in (1, 2, 3)],
        "_heads_end_recovery": [head[k][i2] for k in (1, 2, 3)], "_runtime_s": rt,
    }
    # physical-consistency check: confined layers stay confined, layer 1 stays saturated above its bottom
    hds = flopy.utils.HeadFile(os.path.join(ws, "msb01.hds"))
    hmin = np.min([hds.get_data(totim=tt) for tt in hds.get_times()], axis=0)
    res["_min_head_by_layer"] = [float(hmin[k].min()) for k in range(3)]
    hpre = hds.get_data(totim=1.0)
    res["_max_predev_head_l1"] = float(hpre[0].max())
    hds.close(); z.close()
    assert hpre[0].max() < TOP and hmin[1].min() > BOTM[0] and hmin[2].min() > BOTM[1]   # L1 unconfined, L2-L3 confined
    # head time series at the hospital for the hand check (verify.py)
    res["_t"] = t.tolist(); res["_h2"] = head[2].tolist(); res["_h3"] = head[3].tolist()
    res["_c2"] = comp[2].tolist(); res["_c3"] = comp[3].tolist()
    # cumulative CSUB volumes from the listing file for the volume balance (verify.py)
    res["_zdisp_volume_m3"] = float(zl[0].sum() * dx * dx)
    lst = flopy.utils.Mf6ListBudget(os.path.join(ws, "msb01.lst"))
    cum = lst.get_cumulative()
    res["_cum_budget_last"] = {nm: float(cum[nm][-1]) for nm in cum.dtype.names if "CSUB" in nm.upper() or nm in ("PERCENT_DISCREPANCY",)}
    inc = lst.get_incremental()
    res["_max_abs_pct_discrepancy"] = float(np.abs(inc["PERCENT_DISCREPANCY"]).max())
    if not keep:
        for f in os.listdir(ws):
            if f.endswith((".hds", ".cbc", ".bin")):
                os.remove(os.path.join(ws, f))
    return res


KEYS = ["subsidence_end_pumping_mm", "residual_subsidence_mm", "drawdown_l3_hospital_m"]

if __name__ == "__main__":
    t0 = time.time()
    res = build_and_run(os.path.join(HERE, "run_ref"))
    ans = {k: round(float(res[k]), 4) for k in KEYS}
    ans["verified"] = True
    ans["issues"] = []
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ("_t", "_h2", "_h3", "_c2", "_c3")}, indent=1))
    print("wall time %.1f s" % (time.time() - t0))
