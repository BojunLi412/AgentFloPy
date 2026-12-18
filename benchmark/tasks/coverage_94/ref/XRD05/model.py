"""XRD05 reference: sealing the pathways to the gravel (open borehole grouted, window in the silt jet-grouted)
and low-rate recovery from the gravel, on the handed-over site model (GWF + GWT with MAW/MWT, TVK, HFB; PRT).

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Reads ../../inputs/XRD05/ ; writes answer.json.   Units of the handed-over model: feet and days; ug/L.
"""
import json
import os
import shutil
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import flopy

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parent.parent / "inputs" / "XRD05"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

GPM = 1440.0 / 7.48052                       # ft3/d per US gpm
LB_PER_UGL_FT3 = 28.316847e-9 * 2.20462262   # (ug/L x ft3) -> lb
YEAR = 365.0
NROW0, NCOL0, DELTA0 = 40, 50, 20.0          # grid of the handed-over model
Q_EW_GPM = 2.0
EW = (24, 24)                                # row, column of EW-1 (1-based); screen -12 to -34 ft: layers 3 and 4
EW_SCREEN = (-12.0, -34.0)
EW_RADIUS = 0.25
MW5 = (1, 21, 24)                            # monitoring well MW-5 in the upper sand: layer, row, column
T_MW5_YR = 10.0
K_GROUT = 1.0e-7 / 30.48 * 86400.0           # 1e-7 cm/s -> 2.835e-4 ft/d
BG_COLS, BG_CONC = (18, 32), 15.0            # off-site benzene in the gravel inflow: layers 3 and 4, row 1
PORO = [0.30, 0.40, 0.25, 0.25]
RHOB_G_CM3 = 1.7
KD_L_PER_KG = [0.25, 1.0, 0.05, 0.05]        # L/kg = cm3/g, so rho_b [g/cm3] x Kd is dimensionless
HALF_LIFE_D = 5.0 * YEAR
AL, ATH, ATV = 10.0, 1.0, 0.1                # ft
PERIODS = [(1 * YEAR, 12), (1 * YEAR, 12), (8 * YEAR, 96)]


def tmp_base():
    d = os.environ.get("RD_TMP")
    return d if d and os.path.isdir(d) else tempfile.gettempdir()


def run(tvk_k33=True, mwt=True, stop_rule="zone", ghb_conc=True, ew_layers=(3, 4), q_gpm=Q_EW_GPM, gpm=GPM,
        k_grout=K_GROUT, seal_ow=True, grout=True, periods=PERIODS, scheme="TVD", dsp=None, keep=False, ws=None,
        decay_sorbed=0.0, with_prt=True, model_dir=None, xt3d_off=False, lb=LB_PER_UGL_FT3, well_subcells='all',
        zone_footprint=False):
    ws = Path(ws or tempfile.mkdtemp(prefix="xrd05_", dir=tmp_base()))
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(model_dir or INPUTS / "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(str(ws))
    gwf = sim.get_model("site")
    dis = gwf.dis
    nlay, nrow, ncol = dis.nlay.get_data(), dis.nrow.get_data(), dis.ncol.get_data()
    delta = float(dis.delr.array[0])
    r = int(round(DELTA0 / delta))               # 1 for the handed-over model, 2 for the refined check
    assert (nlay, nrow, ncol) == (4, NROW0 * r, NCOL0 * r)
    top, botm = dis.top.array, dis.botm.array
    shape = (nlay, nrow, ncol)

    def sub(row1, col1):
        """0-based (row, col) of all cells of the current grid inside the handed-over cell (row1, col1)."""
        return [((row1 - 1) * r + a, (col1 - 1) * r + b) for a in range(r) for b in range(r)]
    sim.tdis.nper = len(periods)
    sim.tdis.perioddata = [(p[0], p[1], 1.0) for p in periods]
    # ---- boundary inflow with off-site benzene: GHB rebuilt with an auxiliary concentration
    old = gwf.ghb.stress_period_data.get_data()[0]
    ghb = []
    for g in old:
        k, i, j = g["cellid"]
        c = BG_CONC if (ghb_conc and k >= 2 and BG_COLS[0] <= j // r + 1 <= BG_COLS[1]) else 0.0
        ghb.append(((k, i, j), float(g["bhead"]), float(g["cond"]), c))
    assert len(ghb) == 150 * r and sum(1 for g in ghb if g[3] > 0) == (30 * r if ghb_conc else 0)
    gwf.remove_package("ghb")
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, auxiliary=["CONCENTRATION"], pname="GHB")
    # ---- wells: OW-3 as in the handed-over model (open borehole, grouted after year 1) and the new EW-1
    mpk, mcn = gwf.maw.packagedata.get_data(), gwf.maw.connectiondata.get_data()
    assert len(mpk) == 1 and len(mcn) in (2, 2 * r * r)
    ewcells = [(lay - 1, i, j) for lay in ew_layers for i, j in (sub(*EW)[:1] if well_subcells == 'one' else sub(*EW))]
    pk = [(0, float(mpk[0]["radius"]), float(mpk[0]["bottom"]), float(mpk[0]["strt"]), "THIEM", len(mcn)),
          (1, EW_RADIUS, EW_SCREEN[1], 8.0, "THIEM", len(ewcells))]
    cn = [(0, n, tuple(c["cellid"]), float(c["scrn_top"]), float(c["scrn_bot"]), -999.0, -999.0)
          for n, c in enumerate(mcn)]
    for n, (k, i, j) in enumerate(ewcells):
        st = min(EW_SCREEN[0], (top[i, j] if k == 0 else botm[k - 1, i, j]))
        sb = max(EW_SCREEN[1], botm[k, i, j])
        cn.append((1, n, (k, i, j), float(st), float(sb), -999.0, -999.0))
    mper = {0: [(0, "RATE", 0.0), (1, "RATE", -q_gpm * gpm)]}
    if seal_ow:
        mper[1] = [(0, "STATUS", "INACTIVE")]
    gwf.remove_package("maw")
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=2, packagedata=pk, connectiondata=cn, perioddata=mper, pname="MAW",
                            save_flows=True, head_filerecord="site.maw.hds", budget_filerecord="site.maw.bud")
    # ---- jet-grout block in the window of the silt from year 2: K and K33 through TVK
    gj = json.loads((INPUTS / "grout_block.geojson").read_text())["features"][0]
    poly = np.array(gj["geometry"]["coordinates"][0])
    glay = int(gj["properties"]["layer"]) - 1
    xc = (np.arange(ncol) + 0.5) * delta
    yc = nrow * delta - (np.arange(nrow) + 0.5) * delta
    gcells = [(glay, i, j) for i in range(nrow) for j in range(ncol)
              if poly[:, 0].min() < xc[j] < poly[:, 0].max() and poly[:, 1].min() < yc[i] < poly[:, 1].max()]
    assert len(gcells) == 12 * r * r and abs(len(gcells) * delta * delta - 80.0 * 60.0) < 1e-9
    if grout:
        tv = [(c, "K", k_grout) for c in gcells]
        if tvk_k33:
            tv += [(c, "K33", k_grout) for c in gcells]
        flopy.mf6.ModflowUtltvk(gwf.npf, perioddata={2: tv})
    # ---- transport
    df = pd.read_csv(INPUTS / "benzene_2026.csv")
    c0 = np.zeros((nlay, NROW0, NCOL0))
    c0[df["layer"].to_numpy() - 1, df["row"].to_numpy() - 1, df["column"].to_numpy() - 1] = df["benzene_ug_L"].to_numpy()
    c0 = np.repeat(np.repeat(c0, r, axis=1), r, axis=2)
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=1e-6,
                                outer_maximum=100, inner_maximum=500, linear_acceleration="BICGSTAB")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=nrow, ncol=ncol, delr=delta, delc=delta, top=top, botm=botm)
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    # textbook (aL, aTH, aTV) -> MF6: ALH = ALV = aL, ATH1 = aTH, ATH2 = ATV = aTV  (ATH2 would default to ATH1)
    d = dict(alh=AL, alv=AL, ath1=ATH, ath2=ATV, atv=ATV, diffc=0.0)
    d.update(dsp or {})
    d = {k: v for k, v in d.items() if v is not None}
    flopy.mf6.ModflowGwtdsp(gwt, xt3d_off=xt3d_off, **d)
    lam = np.log(2.0) / HALF_LIFE_D
    flopy.mf6.ModflowGwtmst(gwt, porosity=np.ones(shape) * np.array(PORO)[:, None, None], sorption="LINEAR",
                            bulk_density=RHOB_G_CM3, distcoef=np.ones(shape) * np.array(KD_L_PER_KG)[:, None, None],
                            first_order_decay=True, decay=lam, decay_sorbed=decay_sorbed)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("GHB", "AUX", "CONCENTRATION")])
    if mwt:
        flopy.mf6.ModflowGwtmwt(gwt, packagedata=[(0, 0.0), (1, 0.0)], pname="MAW", flow_package_name="MAW",
                                save_flows=True, concentration_filerecord="gwt.mwt.ucn",
                                budget_filerecord="gwt.mwt.bud")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="site", exgmnameb="gwt")
    # ---- particles: released at the start of period 3 (both sealing works done) and tracked to the end of
    #      their paths; a particle that enters a cell screened by EW-1 stops there (stop zone)
    if with_prt:
        prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
        flopy.mf6.ModflowPrtdis(prt, nlay=nlay, nrow=nrow, ncol=ncol, delr=delta, delc=delta, top=top, botm=botm)
        izone = np.zeros(shape, dtype=int)
        # the capture rule refers to the cells of the handed-over grid: on a refined comparison grid the stop zone
        # can be set to all sub-cells of the 20 ft cell (zone_footprint) although the well sits in one of them
        zcells = [(lay - 1, i, j) for lay in ew_layers for i, j in sub(*EW)] if zone_footprint else ewcells
        for c in zcells:
            izone[c] = 1
        flopy.mf6.ModflowPrtmip(prt, porosity=np.ones(shape) * np.array(PORO)[:, None, None], izone=izone)
        rp = pd.read_csv(INPUTS / "release_points.csv")
        rel = []
        for n, p in enumerate(rp.itertuples()):
            i, j = int((nrow * delta - p.y_ft) // delta), int(p.x_ft // delta)
            k = int(np.searchsorted(-botm[:, i, j], -p.z_ft))
            rel.append((n, (k, i, j), p.x_ft, p.y_ft, p.z_ft))
        assert len(rel) == 32 and all(c[1][0] == 2 for c in rel)
        kw = dict(nreleasepts=len(rel), packagedata=rel, perioddata={2: ["FIRST"]}, pname="PRP",
                  extend_tracking=True, exit_solve_tolerance=1e-7)
        if stop_rule == "zone":
            kw["istopzone"] = 1
        elif stop_rule == "weak":
            kw["stop_at_weak_sink"] = True
        flopy.mf6.ModflowPrtprp(prt, **kw)
        flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv", track_release=True, track_terminate=True)
        flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="site", exgmnameb="prt")
        ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
        sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    rt = time.time() - t0
    assert ok, (ws / "mfsim.lst").read_text()[-2000:]
    # ---- results
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    times = np.array(u.get_times())
    mwc = [(MW5[0] - 1, i, j) for i, j in sub(MW5[1], MW5[2])]
    cmw = np.array([np.mean([u.get_data(totim=t)[c] for c in mwc]) for t in times])
    i5 = int(np.argmin(np.abs(times - T_MW5_YR * YEAR)))
    assert abs(times[i5] - T_MW5_YR * YEAR) < 1e-6
    cend = u.get_data(totim=times[-1])
    u.close()
    cew_layers = [float(np.mean([cend[c] for c in ewcells if c[0] == lay - 1])) for lay in ew_layers]
    dts = np.diff(np.concatenate([[0.0], times]))
    q_ew = q_gpm * gpm
    cb = flopy.utils.CellBudgetFile(str(ws / "site.cbc"), precision="double")
    mw = cb.get_data(text="MAW")
    cb.close()
    if mwt:
        mu = flopy.utils.HeadFile(str(ws / "gwt.mwt.ucn"), text="CONCENTRATION")
        cwell = np.array([mu.get_data(totim=t).ravel()[1] for t in times])
        mu.close()
        mb = flopy.utils.CellBudgetFile(str(ws / "gwt.mwt.bud"), precision="double")
        removed = 0.0
        for (ks, kp), dt in zip(mb.get_kstpkper(), dts):
            rr = mb.get_data(kstpkper=(ks, kp), text="RATE")[0]
            removed += -float(rr["q"][rr["node"] == 2].sum()) * dt      # well 2 = EW-1; withdrawal is negative
        mb.close()
        assert abs(removed - float(np.sum(cwell * q_ew * dts))) < 1e-6 * removed    # = rate x wellbore concentration
    else:                                    # without MWT: flow-weighted cell concentrations with the MAW flows
        nodes = np.array([c[0] * nrow * ncol + c[1] * ncol + c[2] + 1 for c in ewcells])
        m = mw[-1]
        qs = np.array([float(m["q"][m["node"] == n].sum()) for n in nodes])
        uu = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
        cwell = np.array([float(sum(q * uu.get_data(totim=t)[c] for q, c in zip(qs, ewcells)) / qs.sum()) for t in times])
        uu.close()
        removed = float(np.sum(cwell * q_ew * dts))
    res = {
        "mass_removed_lb": removed * lb,
        "c_ew1_10yr_ug_L": float(cwell[-1]),
        "c_mw5_10yr_ug_L": float(cmw[i5]),
        "capture_fraction_ew1": None,
        "_c_ew1_cells_by_layer_10yr": cew_layers,
        "_c_mw5_yearly": [round(float(v), 1) for v in cmw[len(cmw) // 10 - 1::len(cmw) // 10]],
        "_c_ew1_yearly": [round(float(v), 1) for v in cwell[len(cmw) // 10 - 1::len(cmw) // 10]],
        "_runtime_s": rt, "_c_min": float(cend.min()),
        "_mw5_peak_after_grout": float(cmw[times > 2 * YEAR].max()),
        "_mw5_peak_time_yr": float(times[times > 2 * YEAR][int(np.argmax(cmw[times > 2 * YEAR]))] / YEAR),
        "_mw5_at_3_4_5_7_10yr": [round(float(cmw[int(np.argmin(np.abs(times - y * YEAR)))]), 1) for y in (3, 4, 5, 7, 10)],
        "_l1_r30_10yr": float(np.mean([cend[(0, i, j)] for i, j in sub(30, 24)])),
    }
    lst = (ws / "site.lst").read_text()
    disc = [float(x.split("=")[1].split()[0]) for x in lst.split("\n") if "PERCENT DISCREPANCY" in x]
    res["_flow_budget_discrepancy_max_pct"] = float(np.max(np.abs(disc)))
    res["_maw_flows_first_step"] = [round(float(q), 2) for q in mw[0]["q"]]
    res["_maw_flows_last_step"] = [round(float(q), 2) for q in mw[-1]["q"]]
    hf = flopy.utils.HeadFile(str(ws / "site.hds"))
    h = hf.get_data(totim=hf.get_times()[-1])
    hf.close()
    res["_min_sat_thickness_l1_ft"] = float((h[0] - botm[0]).min())
    res["_head_l1_minus_gravel_at_window_ft"] = float(np.mean([h[0][c[1:]] - h[2][c[1:]] for c in gcells]))
    if with_prt:
        trk = pd.read_csv(ws / "prt.trk.csv")
        end = trk.sort_values(["irpt", "t"]).groupby("irpt").tail(1)
        nodes = [c[0] * nrow * ncol + c[1] * ncol + c[2] + 1 for c in zcells]
        cap = end["icell"].isin(nodes) & ~end["istatus"].isin([1, 10])
        res["capture_fraction_ew1"] = float(cap.sum() / len(end))
        res["_prt_status"] = {int(k): int(v) for k, v in zip(*np.unique(end["istatus"], return_counts=True))}
        res["_prt_captured"] = int(cap.sum())
        res["_prt_captured_ids"] = sorted(int(v) for v in end["irpt"][cap])
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return res


KEYS = ["mass_removed_lb", "c_ew1_10yr_ug_L", "c_mw5_10yr_ug_L", "capture_fraction_ew1"]

if __name__ == "__main__":
    t0 = time.time()
    r = run()
    (HERE / "answer.json").write_text(json.dumps({k: (round(float(r[k]), 4) if r[k] is not None else None) for k in KEYS}, indent=1))
    print(json.dumps({k: (float(v) if isinstance(v, np.floating) else v) for k, v in r.items()}, indent=1))
    print("wall time", round(time.time() - t0, 1), "s")
