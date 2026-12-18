"""HSB02 reference: time until subsidence under a railway reaches its limit (delay interbeds, head-based CSUB, feet).

Units: feet, days.  Writes answer.json next to this file.
Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py      (about 1 minute)
"""
import json, os, re, shutil, sys, time
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

# ---- numbers stated in the request -------------------------------------------------------------------------------
NROW, NCOL, DX = 36, 48, 660.0                   # 4.5 mi (N-S) x 6 mi (E-W), 1/8-mile cells
TOP, BOTM = 400.0, [275.0, 250.0, -350.0]        # ft above datum: upper sand / blue clay / lower aquifer system
H0 = 380.0                                       # level pre-pumping head in all layers; canal stage
K1, KV1, SY1, THETA_SAND = 30.0, 3.0, 0.12, 0.32
K2, KV2, THETA_CAP = 1.0e-3, 1.6e-4, 0.45        # blue clay (taken as incompressible)
K3_WEST, K3_EAST = 9.0, 5.5                      # layer 3: columns 1-24 / 25-48 ; Kv = K/10
SSKE_SAND = 3.0e-7                               # 1/ft, layer-3 sand
LENS_A = [8.0, 12.0, 20.0, 14.0, 10.0, 26.0]     # ft, old lake-bed area: rows 10-27, columns 19-40
LENS_B = [6.0, 10.0, 9.0, 15.0]                  # ft, elsewhere
AREA_A = (10, 27, 19, 40)                        # row0, row1, col0, col1 (1-based, inclusive)
KV_CLAY, SSKE_CLAY, SSKV_CLAY, THETA_CLAY = 1.0e-5, 1.5e-6, 2.0e-4, 0.45
PRECON_HEAD = 365.0                              # ft, preconsolidation head of the lenses (15 ft below the initial head)
WELLS = [(8, 22, 360.0), (16, 14, 280.0), (27, 26, 320.0)]   # row, col, US gal/min (layer 3)
TRACK = (18, 38)                                 # monitoring point (row, col)
LIMIT_FT = 0.20
YEARS, DPY = 25, 365.25
GAMMAW_FT, BETA_FT = 62.4, 2.2e-8                # lb/ft3, ft2/lb
GPM_TO_CFD = 1440.0 / 7.48052                    # 192.50 ft3/d per US gal/min
NSTP_PER_YEAR = 48


def equivalent(lenses):
    """Equivalent delay-interbed system: thickness of one bed and number of beds (rule stated in the request)."""
    b = np.asarray(lenses)
    beq = float(np.sqrt((b ** 2).sum() / len(b)))
    return beq, float(b.sum() / beq)


def build_and_run(ws, gpm_to_cfd=GPM_TO_CFD, gammaw=GAMMAW_FT, beta=BETA_FT, lens_mode="equivalent", pcs0=PRECON_HEAD - H0,
                  h0_delay=0.0, nstp_per_year=NSTP_PER_YEAR, refine=1, variablecv=False, newton=False, cont=False,
                  ndelaycells=None, csub_extra=None, ims=None, keep=False):
    shutil.rmtree(ws, ignore_errors=True)
    nrow, ncol, dx = NROW * refine, NCOL * refine, DX / refine
    assert abs(nrow * dx - 4.5 * 5280) < 1e-6 and abs(ncol * dx - 6 * 5280) < 1e-6
    sim = flopy.mf6.MFSimulation(sim_name="hsb02", sim_ws=ws, exe_name=MF6, continue_=True if cont else None)
    flopy.mf6.ModflowTdis(sim, nper=YEARS, perioddata=[(DPY, nstp_per_year, 1.0)] * YEARS, time_units="days")
    if ims is None:      # reference solver: tight closure, enough outer iterations for the slowly converging delay beds
        ims = dict(complexity="SIMPLE", outer_dvclose=1e-5, inner_dvclose=1e-6, rcloserecord=1e-3, outer_maximum=1000,
                   inner_maximum=300, linear_acceleration="bicgstab")
    flopy.mf6.ModflowIms(sim, print_option="summary", **ims)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="hsb02", save_flows=True, newtonoptions="NEWTON" if newton else None)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOTM, length_units="feet")
    rr, cc = np.arange(nrow) // refine, np.arange(ncol) // refine
    k3 = np.where(cc <= 23, K3_WEST, K3_EAST)[None, :].repeat(nrow, axis=0)
    assert (cc <= 23).sum() == 24 * refine
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=[K1, K2, k3], k33=[KV1, KV2, k3 / 10.0],
                            cvoptions=[(True,)] if variablecv else None)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], ss=0.0, sy=SY1, transient={0: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((0, nrow - 1, c), H0) for c in range(ncol)]})
    wel = []
    for (r, c, gpm) in WELLS:
        for i in range(refine):
            for j in range(refine):
                wel.append(((2, (r - 1) * refine + i, (c - 1) * refine + j), -gpm * gpm_to_cfd / refine ** 2))
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: wel})
    in_a = ((rr[:, None] >= AREA_A[0] - 1) & (rr[:, None] <= AREA_A[1] - 1) & (cc[None, :] >= AREA_A[2] - 1) & (cc[None, :] <= AREA_A[3] - 1))
    assert in_a.sum() == 18 * 22 * refine ** 2                       # 18 rows x 22 columns
    assert abs(sum(LENS_A) - 90.0) < 1e-9 and abs(sum(LENS_B) - 40.0) < 1e-9
    assert in_a[(TRACK[0] - 1) * refine, (TRACK[1] - 1) * refine]    # the monitoring point lies in the lake-bed area
    pk, n = [], 0
    for r in range(nrow):
        for c in range(ncol):
            lenses = LENS_A if in_a[r, c] else LENS_B
            if lens_mode == "equivalent":
                thick, rnb = equivalent(lenses)
            elif lens_mode == "total_one_bed":          # one bed with the total clay thickness
                thick, rnb = sum(lenses), 1.0
            elif lens_mode == "equivalent_total":       # trap: THICK = aggregate thickness of the system, RNB = n_equiv
                thick, rnb = sum(lenses), equivalent(lenses)[1]
            else:
                raise ValueError(lens_mode)
            pk.append((n, (2, r, c), "delay", pcs0, thick, rnb, SSKV_CLAY, SSKE_CLAY, THETA_CLAY, KV_CLAY, h0_delay)); n += 1
    tr, tc = (TRACK[0] - 1) * refine, (TRACK[1] - 1) * refine
    cells = [(tr + i, tc + j) for i in range(refine) for j in range(refine)]
    obs = {"hsb02.csub.obs.csv": [(f"c{k + 1}_{i}", "compaction-cell", (k, r, c)) for k in range(3) for i, (r, c) in enumerate(cells)]}
    ckw = dict(csub_extra) if csub_extra is not None else dict(head_based=True)
    flopy.mf6.ModflowGwfcsub(gwf, gammaw=gammaw, beta=beta, ndelaycells=ndelaycells, ninterbeds=len(pk),
                             cg_ske_cr=[0.0, 0.0, SSKE_SAND], cg_theta=[THETA_SAND, THETA_CAP, THETA_SAND], packagedata=pk,
                             observations=obs, zdisplacement_filerecord="hsb02.zdis.bin", **ckw)
    hobs = {"hsb02.head.obs.csv": [(f"h{k + 1}_{i}", "head", (k, r, c)) for k in range(3) for i, (r, c) in enumerate(cells)]}
    flopy.mf6.ModflowUtlobs(gwf, continuous=hobs)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="hsb02.hds", saverecord=[("HEAD", "LAST")], printrecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    rt = time.time() - t0
    lsttxt = open(os.path.join(ws, "mfsim.lst")).read()
    assert ok, "MF6 failed: " + lsttxt[-600:]
    import pandas as pd
    co = pd.read_csv(os.path.join(ws, "hsb02.csub.obs.csv"))
    ho = pd.read_csv(os.path.join(ws, "hsb02.head.obs.csv"))
    t = co["time"].values
    comp = {k: co[[c for c in co.columns if c.startswith(f"C{k}_")]].mean(axis=1).values for k in (1, 2, 3)}
    head = {k: ho[[c for c in ho.columns if c.startswith(f"H{k}_")]].mean(axis=1).values for k in (1, 2, 3)}
    sub = comp[1] + comp[2] + comp[3]
    tt, ss = np.concatenate([[0.0], t]), np.concatenate([[0.0], sub])
    idx = np.where(ss >= LIMIT_FT)[0]
    t_lim = float("nan")
    if len(idx):                                 # linear interpolation between the bracketing time steps
        i = idx[0]
        t_lim = float(tt[i - 1] + (LIMIT_FT - ss[i - 1]) / (ss[i] - ss[i - 1]) * (tt[i] - tt[i - 1]))
    i3 = int(np.argmin(np.abs(tt - 3 * DPY)))
    assert abs(tt[i3] - 3 * DPY) < 1e-6 and abs(tt[-1] - YEARS * DPY) < 1e-5     # year ends are time-step ends
    lst = flopy.utils.Mf6ListBudget(os.path.join(ws, "hsb02.lst"))
    inc, cum = lst.get_incremental(), lst.get_cumulative()
    hds = flopy.utils.HeadFile(os.path.join(ws, "hsb02.hds"))
    hlast = hds.get_data(totim=hds.get_times()[-1]); hds.close()
    z = flopy.utils.HeadFile(os.path.join(ws, "hsb02.zdis.bin"), text="CSUB-ZDISPLACE")
    zl = z.get_data(totim=z.get_times()[-1]); z.close()
    zt = float(np.mean([zl[0, r, c] for (r, c) in cells]))
    assert abs(zt - sub[-1]) < 1e-9
    its = [int(x) for x in re.findall(r"(\d+) CALLS TO NUMERICAL SOLUTION", lsttxt)]
    res = {"time_to_limit_days": t_lim, "subsidence_3yr_ft": float(ss[i3]), "subsidence_25yr_ft": float(sub[-1]),
           "drawdown_25yr_ft": float(H0 - head[3][-1]),
           "_comp_by_layer_25yr_ft": [float(comp[k][-1]) for k in (1, 2, 3)], "_drawdown_l1_25yr_ft": float(H0 - head[1][-1]),
           "_max_abs_pct_discrepancy": float(np.abs(inc["PERCENT_DISCREPANCY"]).max()),
           "_min_head_by_layer": [float(hlast[k].min()) for k in range(3)], "_runtime_s": rt,
           "_outer_iterations_max_mean": [max(its), float(np.mean(its))],
           "_nonconverged_steps": re.findall(r"convergence failure occurred\s+(\d+)", lsttxt),
           "_zdisp_volume_ft3": float(zl[0].sum() * dx * dx),
           "_cum_csub": {nm: float(cum[nm][-1]) for nm in cum.dtype.names if "CSUB" in nm.upper()},
           "_t": tt.tolist(), "_sub": ss.tolist(), "_h3": [H0] + head[3].tolist(), "_c3": [0.0] + comp[3].tolist()}
    if not keep:
        for f in os.listdir(ws):
            if f.endswith((".hds", ".cbc", ".bin")):
                os.remove(os.path.join(ws, f))
    return res


KEYS = ["time_to_limit_days", "subsidence_3yr_ft", "subsidence_25yr_ft", "drawdown_25yr_ft"]
SERIES = ("_t", "_sub", "_h3", "_c3")

if __name__ == "__main__":
    t0 = time.time()
    res = build_and_run(os.path.join(HERE, "run_ref"))
    ans = {k: round(float(res[k]), 4) for k in KEYS}
    ans["verified"] = True
    ans["issues"] = []
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in SERIES}, indent=1))
    print("equivalent beds A, B:", equivalent(LENS_A), equivalent(LENS_B))
    print("wall time %.1f s" % (time.time() - t0))
