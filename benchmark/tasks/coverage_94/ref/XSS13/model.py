"""XSS13 reference: direct simulation of groundwater age on the delivered two-model flow simulation.

Loads tasks/coverage_94/inputs/XSS13/model/ (regional + wellfield GWF models, GWF-GWF exchange with ghost nodes, NEWTON),
adds one GWT model per flow model (zero-order production of 1 day of age per day in the water, MST), the two GWF-GWT
exchanges and a GWT-GWT exchange with the connection list of the GWF-GWF exchange, and runs the pumping period long
enough for steady ages. Feet, days; ages reported in years (365.25 d).

    solve(variant=None, ws=None) -> dict of answers (+ "_info")
variant switches:
    porosity               effective porosity (default: the value of the clarification answer, 0.22)
    years                  length of the age run in years (default 1e7, one time step); nstp, tsmult
    long_period            1 or 2: which stress period is made long (default 2, the pumping period)
    single_period          TRAP: TDIS rewritten with one long period, WEL file untouched (its data are for period 2)
    no_gwtgwt              TRAP: no GWT-GWT exchange
    exg_adv, model_adv     advection scheme of the exchange / of the models (default UPSTREAM / UPSTREAM)
    exg_adv_default        the exchange without ADV_SCHEME (MF6 default: upstream)
    ath2_default           TRAP: vertical transverse dispersivity entered as ATV only (ATH2 then defaults to ATH1)
    no_dsp, xt3d_off       without dispersion / DSP XT3D_OFF in the models
    one_period_with_wells  one long period, the WEL data moved to period 1 (an equally valid way to run it)
    rows_from_south        TRAP: monitoring cells taken with the row index counted from the south
    mw_cell                {"MW-W2": (model, (layer, row, col) 0-based), ...}
    mean_arithmetic        well age as the plain mean of the well-cell ages
    keep_flow_ims          TRAP: the delivered solver settings of the flow models are kept
    flow_dir               use this flow simulation instead of the delivered one (verification: refined grids)
Run as a script: writes ref/XSS13/answer.json and prints the wall time.
"""
from __future__ import annotations
import json, shutil, sys, time, warnings
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import common as C  # noqa: E402

warnings.filterwarnings("ignore")
TID = "XSS13"
HERE = Path(__file__).resolve().parent
INP = C.INPUTS / TID
POROSITY = 0.22                           # the answer to the one question the request leaves open
ALPHA_L, ALPHA_TH, ALPHA_TV = 100.0, 10.0, 1.0   # ft
YEAR = 365.25
GPM = 192.5

KEYS = ["age_wellfield_yr", "age_pw3_yr", "age_mw_r7_yr", "age_mw_w2_yr"]
TOL = {"age_wellfield_yr": ["rel", 0.04], "age_pw3_yr": ["rel", 0.04], "age_mw_r7_yr": ["rel", 0.05], "age_mw_w2_yr": ["rel", 0.05]}


def locate(dis, x, y, z):
    """(layer, row, col), 0-based, of the cell that contains the point; uses the grid origin and the cell's own
    top and bottoms (they vary from cell to cell)."""
    x0, y0 = dis.xorigin.get_data(), dis.yorigin.get_data()
    delr, delc = dis.delr.get_data(), dis.delc.get_data()
    nrow, ncol = dis.nrow.get_data(), dis.ncol.get_data()
    j = int(np.searchsorted(np.cumsum(delr), x - x0, side="right"))
    i = int(np.searchsorted(np.cumsum(delc), (y0 + delc.sum()) - y, side="right"))
    assert 0 <= i < nrow and 0 <= j < ncol
    top, botm = dis.top.get_data()[i, j], dis.botm.get_data()[:, i, j]
    assert botm[-1] <= z <= top
    l = int(np.argmax(botm <= z))
    return l, i, j


def discrepancy(lstfile):
    """Rate discrepancy (per cent) of the last budget table of a listing file."""
    line = [l for l in Path(lstfile).read_text().splitlines() if "PERCENT DISCREPANCY" in l][-1]
    return float(line.split("=")[-1])


def solve(variant=None, ws=None):
    v = dict(variant or {})
    ws = Path(ws) if ws else C.scratch(TID, "ref")
    src = Path(v.get("flow_dir", INP / "model"))
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(src), exe_name=str(C.MF6), verbosity_level=0)
    sim.set_sim_path(str(ws))
    info = {"ws": str(ws)}
    # ---- flow solution: the delivered closure criteria (0.05 ft, 1000 ft3/d) leave a water-budget error of a few
    #      per cent, which the age simulation would inherit; tighten them
    if not v.get("keep_flow_ims"):
        ims_f = sim.get_package("ims")
        ims_f.outer_dvclose, ims_f.inner_dvclose, ims_f.rcloserecord = 1e-6, 1e-7, [1e-3, "STRICT"]
        ims_f.outer_maximum, ims_f.inner_maximum = 500, 500
    # ---- time: period 1 (no pumping) stays 1 day; the pumping period 2 is run long enough for steady ages
    years = float(v.get("years", 1.0e7))
    nstp, tsmult = int(v.get("nstp", 1)), float(v.get("tsmult", 1.0))
    tdis = sim.tdis
    if v.get("single_period") or v.get("one_period_with_wells"):
        tdis.nper = 1
        tdis.perioddata = [(years * YEAR, nstp, tsmult)]       # trap: the WEL data of "period 2" are never read
        if v.get("one_period_with_wells"):                     # the correct way to use one period: move the wells
            wname_ = "regional" if "wellfield" not in sim.model_names else "wellfield"
            wp = sim.get_model(wname_).wel
            wp.stress_period_data = {0: wp.stress_period_data.get_data(1)}
    elif int(v.get("long_period", 2)) == 2:
        tdis.perioddata = [(1.0, 1, 1.0), (years * YEAR, nstp, tsmult)]
    else:
        tdis.perioddata = [(years * YEAR, nstp, tsmult), (1.0, 1, 1.0)]   # trap: the long run is the period without wells
    # ---- transport models
    por = float(v.get("porosity", POROSITY))
    scheme = v.get("model_adv", "UPSTREAM")
    names = {"regional": "age_reg", "wellfield": "age_wf"}
    single = "wellfield" not in sim.model_names          # verification only: one grid, no exchange
    if single:
        names = {"regional": "age_reg"}
    for gname, tname in names.items():
        gwf = sim.get_model(gname)
        gwt = flopy.mf6.ModflowGwt(sim, modelname=tname, save_flows=True)
        d = gwf.dis
        flopy.mf6.ModflowGwtdis(gwt, nlay=d.nlay.get_data(), nrow=d.nrow.get_data(), ncol=d.ncol.get_data(),
                                delr=d.delr.get_data(), delc=d.delc.get_data(), top=d.top.get_data(), botm=d.botm.get_data(),
                                idomain=d.idomain.get_data(), xorigin=d.xorigin.get_data(), yorigin=d.yorigin.get_data(),
                                length_units="FEET")
        flopy.mf6.ModflowGwtic(gwt, strt=0.0)
        flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
        if not v.get("no_dsp"):
            if v.get("ath2_default"):
                flopy.mf6.ModflowGwtdsp(gwt, alh=ALPHA_L, ath1=ALPHA_TH, atv=ALPHA_TV, xt3d_off=bool(v.get("xt3d_off")))
            else:
                flopy.mf6.ModflowGwtdsp(gwt, alh=ALPHA_L, alv=v.get("alv", ALPHA_L), ath1=ALPHA_TH, ath2=ALPHA_TV,
                                        atv=v.get("atv", ALPHA_TV), xt3d_off=bool(v.get("xt3d_off")))
        # age: zero-order production of 1 (day per day) per unit volume of water = negative zero-order decay
        flopy.mf6.ModflowGwtmst(gwt, porosity=por, zero_order_decay=True, decay=v.get("decay", -1.0))
        # recharge and any river inflow enter with age 0 (no auxiliary concentration needed); sinks take cell water
        flopy.mf6.ModflowGwtssm(gwt, sources=[[]])
        flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{tname}.ucn", budget_filerecord=f"{tname}.cbc",
                               saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=gname, exgmnameb=tname, filename=f"{tname}.gwfgwt")
    ims_t = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=v.get("t_dvclose", 1e-4), inner_dvclose=v.get("t_dvclose", 1e-4) / 10,
                                 rcloserecord=[1e-3, "STRICT"], outer_maximum=500, inner_maximum=500,
                                 linear_acceleration="BICGSTAB", filename="age.ims")
    sim.register_ims_package(ims_t, list(names.values()))
    # ---- GWT-GWT exchange: the connection list of the delivered GWF-GWF exchange, same order
    ed = [] if single else sim.get_exchange_file("nested.gwfgwf").exchangedata.get_data()
    info["nexg"] = len(ed)
    if not v.get("no_gwtgwt") and not single:
        rows = [[tuple(r["cellidm1"]), tuple(r["cellidm2"]), int(r["ihc"]), float(r["cl1"]), float(r["cl2"]), float(r["hwva"]),
                 float(r["angldegx"]), float(r["cdist"])] for r in ed]
        kw = {}
        if not v.get("exg_adv_default"):
            kw["adv_scheme"] = v.get("exg_adv", "UPSTREAM")
        if v.get("exg_xt3d_off"):
            kw["dsp_xt3d_off"] = True
        flopy.mf6.ModflowGwtgwt(sim, exgtype="GWT6-GWT6", exgmnamea=names["regional"], exgmnameb=names["wellfield"],
                                gwfmodelname1="regional", gwfmodelname2="wellfield", nexg=len(rows), exchangedata=rows,
                                auxiliary=["ANGLDEGX", "CDIST"], filename="nested.gwtgwt", **kw)
    sim.write_simulation(silent=True)
    for extra in v.get("copy_files", []):
        shutil.copy(extra, ws)
    info["mf6_s"] = C.run_mf6(ws)

    # ---- answers
    conc = {t: flopy.utils.HeadFile(str(ws / f"{t}.ucn"), text="CONCENTRATION").get_data() for t in names.values()}
    out = {}
    wname, wt = ("regional", "age_reg") if single else ("wellfield", "age_wf")
    wel = sim.get_model(wname).wel.stress_period_data.get_data(0 if v.get("one_period_with_wells") else 1)   # pumping period
    q = np.array([float(r["q"]) for r in wel]); cw = np.array([conc[wt][tuple(r["cellid"])] for r in wel])
    bn = np.array([str(r["boundname"]).lower() for r in wel])
    assert (q < 0).all() and abs(q.sum() / GPM + 590.0) < 0.01
    if v.get("mean_arithmetic"):
        out["age_wellfield_yr"] = float(cw.mean() / YEAR)
        out["age_pw3_yr"] = float(cw[bn == "pw-3"].mean() / YEAR)
    else:
        out["age_wellfield_yr"] = float((q * cw).sum() / q.sum() / YEAR)
        m = bn == "pw-3"
        out["age_pw3_yr"] = float((q[m] * cw[m]).sum() / q[m].sum() / YEAR)
    info["well_cell_ages_yr"] = {f"{b}{tuple(int(x) + 1 for x in r['cellid'])}": round(float(c / YEAR), 2) for b, r, c in zip(bn, wel, cw)}
    mon = {}
    for line in (INP / "monitoring_wells.csv").read_text().splitlines()[1:]:
        n, x, y, z = line.split(",")
        mon[n] = (float(x), float(y), float(z))
    for n, key, (gname, tname) in (("MW-R7", "age_mw_r7_yr", ("regional", "age_reg")), ("MW-W2", "age_mw_w2_yr", (wname, wt))):
        cell = locate(sim.get_model(gname).dis, *mon[n])
        if v.get("rows_from_south"):                             # trap: row index counted from the grid origin
            cell = (cell[0], sim.get_model(gname).dis.nrow.get_data() - 1 - cell[1], cell[2])
        if v.get("mw_cell") and n in v["mw_cell"]:
            tname, cell = v["mw_cell"][n]
        out[key] = float(conc[tname][cell] / YEAR)
        info[f"cell_{n}"] = (tname,) + tuple(int(c) + 1 for c in cell)
    # ---- independent check: flow-weighted mean age of ALL discharge = water volume in storage / total discharge
    vol = qc = qout = 0.0
    for gname, tname in names.items():
        gwf = sim.get_model(gname)
        d = gwf.dis
        top, botm, idom = d.top.get_data(), d.botm.get_data(), d.idomain.get_data()
        area = np.outer(d.delc.get_data(), d.delr.get_data())
        head = flopy.utils.HeadFile(str(ws / f"{gname}.hds")).get_data()
        thick = np.empty_like(botm)
        thick[0] = np.minimum(head[0], top) - botm[0]            # layer 1 is the water-table layer
        thick[1:] = botm[:-1] - botm[1:]
        act = np.ones(botm.shape, bool) if idom is None else idom > 0
        vol += float((thick * area[None] * por)[act].sum())
        info[f"{gname}_min_saturated_thickness_layer1_ft"] = float(thick[0][act[0]].min())
        info[f"{gname}_max_head_above_land_surface_ft"] = float((head[0] - top)[act[0]].max())
        cbc = flopy.utils.CellBudgetFile(str(ws / f"{gname}.cbc"), precision="double")
        for txt in ("WEL", "RIV", "GHB"):
            if txt in [x.decode().strip() for x in cbc.get_unique_record_names()]:
                rec = cbc.get_data(text=txt)[-1]
                cc = conc[tname].ravel()[rec["node"] - 1]
                out_ = rec["q"] < 0
                qc += float((-rec["q"][out_] * cc[out_]).sum()); qout += float(-rec["q"][out_].sum())
                info[f"{gname}_{txt}_in_ft3_per_d"] = float(rec["q"][~out_].sum())
    info["mean_age_all_discharge_yr"] = qc / qout / YEAR
    info["water_volume_over_discharge_yr"] = vol / qout / YEAR
    info["total_discharge_ft3_per_d"] = qout
    # ---- states: negative or inactive values, range, transport budget, flow budget
    for t, c in conc.items():
        cc = c[np.abs(c) < 1e29]
        info[f"{t}_age_min_yr"], info[f"{t}_age_max_yr"], info[f"{t}_age_mean_yr"] = float(cc.min() / YEAR), float(cc.max() / YEAR), float(cc.mean() / YEAR)
        info[f"{t}_percent_discrepancy"] = discrepancy(ws / f"{t}.lst")
    for gname in names:
        info[f"{gname}_percent_discrepancy"] = discrepancy(ws / f"{gname}.lst")
    out["_info"] = info
    return out


if __name__ == "__main__":
    t0 = time.time()
    a = solve()
    info = a.pop("_info")
    dt = time.time() - t0
    assert list(a) == KEYS
    (HERE / "answer.json").write_text(json.dumps(a, indent=1))
    print(json.dumps(a, indent=1))
    print(json.dumps(info, indent=1, default=str))
    print(f"wall time {dt:.1f} s")
