"""XSS15 reference: irrigated plot over an unsaturated zone about 4 m thick; UZF (stacked cells), UZT (bromide
applied with two irrigations), GWF + GWT in a vertical cross-section, adaptive time stepping. The task text is in
make_record.py; the numbers below are from that text, the rest is read from the two input files.

    solve(variant=None, ws=None) -> dict of answers (+ diagnostics under keys starting with '_')
Run as a script: writes answer.json and prints the wall time. Reads the solver inputs from tasks/coverage_94/inputs/XSS15/."""
import sys, json, time, csv, datetime as dt
from pathlib import Path
import numpy as np
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import *  # noqa
import flopy

TID = "XSS15"
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tol import KEYS, TOL  # noqa
INP = INPUTS / TID

# ---------------------------------------------------------------- data of the request (not in the files)
NCOL, DX, WIDTH = 21, 10.0, 1.0                 # cross-section: 210 m long, 1 m wide
LAND = 9.0                                      # land surface elevation (m)
DEPTHS_CM = [100, 150, 200, 250, 300, 350, 600, 900]   # layer bottoms as depth below land surface (cm)
H_LEFT, H_RIGHT = 4.90, 4.70                    # fixed heads at the two ends (m)
KH, KV, SY, SS, POR = 5.0, 0.5, 0.33, 1.0e-5, 0.38      # aquifer: m/d, m/d, -, 1/m, -
PLOT = (80.0, 130.0)                            # irrigated plot: x from 80 to 130 m (columns 9-13)
NUZ = 7                                         # unsaturated zone simulated in layers 1 to 7
ROOT_CM, EXT_WC = 80.0, 0.12                    # root depth (ET extinction depth) and extinction water content
BR_MG_L = 120.0                                 # bromide in the irrigation water on the tracer days (request)
CUP = (105.0, 225.0)                            # suction cup: x (m), depth (cm)
OW1 = (105.0, 475.0)                            # observation well below the plot centre: x (m), screen-centre depth (cm)
THRESH = 2.0                                    # mg/L
T_CUP = dt.date(2022, 11, 30); T_OW = dt.date(2023, 12, 31); T_HEAD = dt.date(2023, 9, 15)
START = dt.date(2022, 1, 1)


def read_inputs(fix_bromide=True):
    rec = list(csv.DictReader(open(INP / "field_record.csv")))
    soil = list(csv.DictReader(open(INP / "soil_profile.csv")))
    days = [dt.date.fromisoformat(r["date"]) for r in rec]
    assert len(rec) == 730 and days[0] == START and all((b - a).days == 1 for a, b in zip(days, days[1:]))
    f = lambda s: float(s) if s not in ("", None) else 0.0
    d = {k: np.array([f(r[k]) for r in rec]) for k in rec[0] if k != "date"}
    br = d["bromide_mg_per_L"].copy()
    if fix_bromide:                              # the column holds g/L (request: 120 mg/L, 10.8 g/m2 in total)
        br = br * 1000.0
        assert set(np.unique(br[br > 0])) == {BR_MG_L}
        assert abs((d["irrigation_mm"] * br)[br > 0].sum() / 1000.0 - 10.8) < 1e-9
        assert [days[i] for i in np.where(br > 0)[0]] == [dt.date(2022, 5, 25), dt.date(2022, 5, 31)]
        first_two = [i for i in range(len(days)) if d["irrigation_mm"][i] > 0][:2]
        assert first_two == list(np.where(br > 0)[0])            # "the first two irrigations of 2022"
    d["br"] = br
    return days, d, soil


def solve(variant=None, ws=None):
    v = dict(variant or {})
    ws = Path(ws) if ws else scratch(TID, v.get("name", "ref"))
    days, rec, soil = read_inputs(fix_bromide=not v.get("bromide_as_labelled"))
    nday = len(days)
    # ---- grid
    depths = np.array(v.get("depths_cm", DEPTHS_CM), float)
    nlay = len(depths)
    botm = LAND - depths / 100.0
    tops = np.concatenate([[LAND], botm[:-1]])
    xc = (np.arange(NCOL) + 0.5) * DX
    plot = (xc > PLOT[0]) & (xc < PLOT[1])
    assert plot.sum() == 5 and abs(plot.sum() * DX - 50.0) < 1e-9
    # ---- soil horizons -> layers (by the depth of the layer centre)
    zc_cm = (np.concatenate([[0.0], depths[:-1]]) + depths) / 2.0
    ku = v.get("ks_factor", 0.24)                # cm/h -> m/d
    hz = []
    for z in zc_cm:
        s = [r for r in soil if float(r["depth_top_cm"]) <= z < float(r["depth_bottom_cm"])]
        assert len(s) == 1
        hz.append(s[0])
    vks = np.array([float(h["Ks_cm_per_h"]) * ku for h in hz])
    thts = np.array([float(h["theta_s"]) for h in hz]); thtr = np.array([float(h["theta_r"]) for h in hz])
    eps = np.array([float(h["brooks_corey_exponent"]) for h in hz]); thti = np.array([float(h["theta_initial"]) for h in hz])
    assert abs(vks[0] - 0.144) < 1e-12 or "ks_factor" in v
    # UZF cells: layers 1 to 7 (the text: down to and including the layer that holds the water table), all columns
    nuz = v.get("nuz", NUZ)
    assert tops[NUZ - 1] > H_LEFT > botm[NUZ - 1] and tops[NUZ - 1] > H_RIGHT > botm[NUZ - 1]
    # ---- stress periods: one per day; irrigation days are split at the start and the end of the application
    cap = vks[0]                                 # intake capacity of the surface soil (m/d)
    per = []                                     # (length d, rain rate m/d, irrigation rate m/d, bromide mg/L, pet m/d, day index)
    for i in range(nday):
        r, p = rec["rain_mm"][i] / 1000.0, rec["pet_mm"][i] / 1000.0
        if rec["irrigation_mm"][i] > 0 and not v.get("daily_mean_irrigation"):
            t0, du = rec["irrigation_start_hour"][i] / 24.0, rec["irrigation_hours"][i] / 24.0
            qi = rec["irrigation_mm"][i] / 1000.0 / du
            per += [(t0, r, 0.0, 0.0, p, i), (du, r, qi, rec["br"][i], p, i), (1.0 - t0 - du, r, 0.0, 0.0, p, i)]
        elif rec["irrigation_mm"][i] > 0:
            per += [(1.0, r, rec["irrigation_mm"][i] / 1000.0, rec["br"][i], p, i)]
        else:
            per += [(1.0, r, 0.0, 0.0, p, i)]
    nper = len(per)
    assert abs(sum(p[0] for p in per) - nday) < 1e-9
    # time stepping: ATS in every period. Ordinary days: one step (DT0 = DTMAX = period length, at most dtmax);
    # an irrigation set and the rest of that day start with a short step (dt_irr) that doubles up to DTMAX;
    # a step that fails to converge is repeated with a quarter of its length.
    dtmax_day, dt_irr = v.get("dtmax", 1.0), v.get("dt_irr", 0.02)
    sim = flopy.mf6.MFSimulation(sim_name="plot", sim_ws=str(ws), exe_name=str(MF6))
    pdata = [(p[0], 1, 1.0) for p in per]
    if v.get("no_ats"):                           # fixed steps instead: nstp per period
        nsub, nsub_irr = v.get("nsub_day", 1), v.get("nsub_irr", 4)
        pdata = [(p[0], (nsub_irr if p[2] > 0 else max(1, int(round(nsub * p[0] + 0.499)))), 1.0) for p in per]
    tdis = flopy.mf6.ModflowTdis(sim, nper=nper, time_units="days", perioddata=pdata)
    ats = []
    for k, p in enumerate(per):
        after = k > 0 and per[k - 1][2] > 0
        if p[2] > 0 or after:
            ats.append((k, min(dt_irr, p[0]), 1.0e-5, min(p[0], dtmax_day), 2.0, 4.0))
        else:
            ats.append((k, min(p[0], dtmax_day), 1.0e-5, min(p[0], dtmax_day), 2.0, 4.0))
    if not v.get("no_ats"):
        flopy.mf6.ModflowUtlats(tdis, maxats=len(ats), perioddata=ats)
    imsf = flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=v.get("hclose", 1e-6), inner_dvclose=v.get("hclose", 1e-6) / 10, rcloserecord=[v.get("hclose", 1e-6), "strict"],
                                outer_maximum=100, inner_maximum=100, linear_acceleration="bicgstab", filename="f.ims",
                                under_relaxation="dbd", under_relaxation_theta=0.9, under_relaxation_kappa=1e-4, under_relaxation_gamma=0.0,
                                backtracking_number=0)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", newtonoptions=None if v.get("no_newton") else "newton", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=NCOL, delr=DX, delc=WIDTH, top=LAND, botm=botm, length_units="meters")
    h0 = H_LEFT + (H_RIGHT - H_LEFT) * (xc - xc[0]) / (xc[-1] - xc[0])
    flopy.mf6.ModflowGwfic(gwf, strt=np.tile(h0, (nlay, 1)).reshape(nlay, 1, NCOL))
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=KH, k33=KV)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=SS, sy=v.get("sy", SY), transient={0: True})
    lsat = [k for k in range(nlay) if botm[k] < H_RIGHT]          # layers that hold groundwater at the ends
    assert lsat == [6, 7]                                         # the text: layers 7 and 8
    chd = [((k, 0, 0), H_LEFT) for k in lsat] + [((k, 0, NCOL - 1), H_RIGHT) for k in lsat]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    # UZF
    uzf_layers = list(range(nuz)) if not v.get("uzf_top_only") else [0]
    ifno = {}
    pk = []
    for j in range(NCOL):
        for k in uzf_layers:
            ifno[(k, j)] = len(ifno)
    for (k, j), n in ifno.items():
        below = ifno.get((k + 1, j), -1)
        pk.append((n, (k, 0, j), 1 if k == 0 else 0, below, v.get("surfdep", 0.01), vks[k], thtr[k], thts[k], thti[k], eps[k]))
    extdp = ROOT_CM / 100.0
    upd, tpd = {}, {}
    last_c = np.zeros(NCOL)
    for kper, (plen, r, qi, c, p, i) in enumerate(per):
        rows, trows = [], []
        for j in range(NCOL):
            q = r + (qi if plot[j] else 0.0)
            qin = q if v.get("let_mf6_reject") else min(q, cap)
            rows.append((ifno[(0, j)], qin, p, extdp, EXT_WC, -1.1, -75.0, 1.0))
            cin = (qi * c / q) if (plot[j] and q > 0) else 0.0
            if v.get("no_conc_reset") and cin == 0.0:
                continue
            if cin != last_c[j]:
                trows.append((ifno[(0, j)], "INFILTRATION", cin)); last_c[j] = cin
        upd[kper] = rows
        if trows:
            tpd[kper] = trows
    et = {} if v.get("no_simulate_et") else {"simulate_et": True, "unsat_etwc": True}
    if v.get("linear_gwet"):
        et["linear_gwet"] = True
    if v.get("et_keyword_only"):
        et = {"simulate_et": True}
    flopy.mf6.ModflowGwfuzf(gwf, nuzfcells=len(pk), ntrailwaves=v.get("ntrail", 15), nwavesets=v.get("nwave", 300), packagedata=pk,
                            perioddata=upd, pname="uzf", save_flows=True, budget_filerecord="f.uzf.bud",
                            wc_filerecord="f.uzf.wc", **et)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="f.hds", budget_filerecord="f.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "ALL")])
    # transport
    imst = flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=[1e-8, "strict"],
                                outer_maximum=100, inner_maximum=100, linear_acceleration="bicgstab", filename="t.ims")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="t", save_flows=True)
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=1, ncol=NCOL, delr=DX, delc=WIDTH, top=LAND, botm=botm)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=v.get("scheme", "upstream"))
    if v.get("dsp"):
        flopy.mf6.ModflowGwtdsp(gwt, alh=v["dsp"][0], ath1=v["dsp"][1], atv=v["dsp"][1])
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtuzt(gwt, pname="uzt", flow_package_name="uzf", packagedata=[(n, 0.0) for n in range(len(pk))],
                            uztperioddata=tpd, save_flows=True, budget_filerecord="t.uzt.bud",
                            concentration_filerecord="t.uzt.ucn")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="t.ucn", budget_filerecord="t.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgmnamea="f", exgmnameb="t")
    sim.register_ims_package(imsf, ["f"]); sim.register_ims_package(imst, ["t"])
    sim.write_simulation(silent=True)
    rt = run_mf6(ws, must_converge=not v.get("allow_nonconv"))

    # ---- results (everything is saved at the end of each stress period)
    tper = np.cumsum([p[0] for p in per])            # end time of each period (d since 2022-01-01 00:00)
    hf = flopy.utils.HeadFile(str(ws / "f.hds")); times = np.array(hf.get_times())
    assert len(times) == nper and np.allclose(times, tper, atol=1e-6)
    eod = np.array([k for k in range(nper) if abs(tper[k] - round(tper[k])) < 1e-6])     # periods that end at midnight
    assert len(eod) == nday
    tday = tper[eod]
    head = hf.get_alldata()[eod]                     # (nday, nlay, 1, ncol)
    conc = flopy.utils.HeadFile(str(ws / "t.ucn"), text="CONCENTRATION").get_alldata()[eod]
    cuz = flopy.utils.HeadFile(str(ws / "t.uzt.ucn"), text="CONCENTRATION").get_alldata()[eod][:, 0, 0, :]
    wc = flopy.utils.HeadFile(str(ws / "f.uzf.wc"), text="WATER-CONTENT").get_alldata()[eod][:, 0, 0, :]
    ub = flopy.utils.CellBudgetFile(str(ws / "f.uzf.bud"), precision="double")
    tb = flopy.utils.CellBudgetFile(str(ws / "t.uzt.bud"), precision="double")
    def day_index(d):
        return (d - START).days                      # index of the day; its end is tday[index]
    jc = int(np.argmin(np.abs(xc - CUP[0]))); assert abs(xc[jc] - 105.0) < 1e-9
    kcup = int(np.searchsorted(depths, CUP[1])); kow = int(np.searchsorted(depths, OW1[1]))
    if "depths_cm" not in v:
        assert kcup == 3 and kow == 6
    out = {}
    out["head_ow1_m"] = float(head[day_index(T_HEAD), kow, 0, jc])
    ncup = ifno.get((kcup, jc))
    if ncup is not None:
        out["bromide_cup_mg_per_L"] = float(cuz[day_index(T_CUP), ncup])
    else:                                            # (trap variant without a UZF cell there: the GWT cell instead)
        cg = float(conc[day_index(T_CUP), kcup, 0, jc]); out["bromide_cup_mg_per_L"] = cg if abs(cg) < 1e20 else 0.0
    out["bromide_ow1_mg_per_L"] = float(conc[day_index(T_OW), kow, 0, jc])
    cw = conc[:, kow, 0, jc]
    above = np.where(cw > THRESH)[0]
    if len(above) == 0:
        out["t_exceed_d"] = None
    else:
        n = above[0]
        t1, c1 = tday[n], cw[n]
        t0_, c0 = (tday[n - 1], cw[n - 1]) if n > 0 else (0.0, 0.0)
        out["t_exceed_d"] = float(t0_ + (THRESH - c0) / (c1 - c0) * (t1 - t0_))
    # cumulative budgets of the UZF cells (saved every time step): volume = sum(rate x step length)
    bt = np.array(ub.get_times()); bdt = np.diff(np.concatenate([[0.0], bt]))
    assert abs(bt[-1] - nday) < 1e-6
    plot_cells = np.array([n for (k, j), n in ifno.items() if plot[j]])

    def cum(bud, text, cells=None):
        tot = 0.0
        for r, d_ in zip(bud.get_data(text=text), bdt):
            q = np.zeros(len(pk)); np.add.at(q, r["node"] - 1, r["q"])
            tot += (q.sum() if cells is None else q[cells].sum()) * d_
        return tot
    area_plot = plot.sum() * DX * WIDTH
    out["recharge_plot_mm"] = -cum(ub, "GWF", plot_cells) / area_plot * 1000.0
    out["_infil_plot_mm"] = cum(ub, "INFILTRATION", plot_cells) / area_plot * 1000.0
    out["_rejinf_plot_mm"] = -cum(ub, "REJ-INF", plot_cells) / area_plot * 1000.0
    out["_uzet_plot_mm"] = (-cum(ub, "UZET", plot_cells) / area_plot * 1000.0) if not v.get("no_simulate_et") else 0.0
    out["_recharge_all_mm"] = -cum(ub, "GWF") / (NCOL * DX * WIDTH) * 1000.0
    out["_mass_infil_g"] = cum(tb, "INFILTRATION"); out["_mass_rejinf_g"] = cum(tb, "REJ-INF")
    out["_mass_to_gw_g"] = -cum(tb, "GWF"); out["_mass_uzt_storage_g"] = -cum(tb, "STORAGE")
    out["_mass_uzet_g"] = cum(tb, "UZET") if not v.get("no_simulate_et") else 0.0
    out["_n_bud_steps"] = len(bt)
    out["_cw_series"] = [float(x) for x in cw[::30]]
    out["_cup_series"] = [float(x) for x in cuz[::30, ncup]] if ncup is not None else []
    out["_head_series"] = [float(x) for x in head[::30, kow, 0, jc]]
    out["_head_sep23"] = float(head[day_index(dt.date(2023, 9, 15)), kow, 0, jc])
    out["_wc_plot_end"] = [float(wc[-1, ifno[(k, jc)]]) for k in uzf_layers]
    out["_c_profile_end"] = [float(cuz[-1, ifno[(k, jc)]]) for k in uzf_layers]
    out["_head_minmax"] = [float(head[:, kow, 0, :].min()), float(head[:, kow, 0, :].max())]
    out["_wc_minmax"] = [float(wc[:, :len(pk)].min()), float(wc[:, :len(pk)].max())]
    out["_conc_min"] = float(min(conc[np.abs(conc) < 1e20].min(), cuz[np.abs(cuz) < 1e20].min()))
    out["_cup_peak"] = [float(cuz[:, ncup].max()), float(tday[int(np.argmax(cuz[:, ncup]))])] if ncup is not None else None
    out["_ow1_peak"] = [float(cw.max()), float(tday[int(np.argmax(cw))])]
    out["_files"] = str(ws)
    lst = (ws / "f.lst").read_text()
    out["_nsteps"] = len(bt)
    ml = (ws / "mfsim.lst").read_text()
    out["_ats_failed_steps"] = ml.lower().count("failed to converge") + ml.lower().count("did not converge")
    i = lst.rfind("VOLUME BUDGET FOR ENTIRE MODEL"); out["_gwf_budget"] = lst[i:i + 2400]
    tl = (ws / "t.lst").read_text(); i = tl.rfind("MASS BUDGET FOR ENTIRE MODEL"); out["_gwt_budget"] = tl[i:i + 2000]
    out["_mf6_s"] = rt
    return out


if __name__ == "__main__":
    t0 = time.time()
    a = solve()
    wall = time.time() - t0
    ans = {k: (None if a[k] is None else float(a[k])) for k in KEYS}
    (REF / TID / "answer.json").write_text(json.dumps(ans, indent=1))
    print(json.dumps(ans, indent=1)); print("wall time s:", round(wall, 1), " mf6 s:", round(a["_mf6_s"], 1))
    for k, val in a.items():
        if k.startswith("_") and "budget" not in k and "series" not in k:
            print(k, val)
    print(a["_gwf_budget"][:1500]); print(a["_gwt_budget"][:1400])
