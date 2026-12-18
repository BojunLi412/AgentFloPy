"""XSI05 reference: island freshwater lens (delivered DISV model), dispersivity update, drought and boat channel.

    python model.py      loads tasks/coverage_94/inputs/XSI05/model, runs the three stages and writes answer.json
The functions are reused by verify.py and traps/run_traps.py.

Stages
  today    delivered model with the vertical transverse dispersivity raised to 0.15 m, run as delivered (20 years
           from an aquifer full of sea water): its end state is today's lens
  drought  60 months from today's state, recharge multiplied by the monthly factors of recharge_factor.csv,
           gallery abstraction 28 instead of 16 m3/d in months 13-24
  channel  10 years from today's state with the proposed boat channel (sea water in layers 1-4 of the cells whose
           centres lie inside channel.geojson), long-term recharge elsewhere
"""
import csv
import json
import re
import shutil
import time
from pathlib import Path

import flopy
import numpy as np
from shapely.geometry import Point, shape

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parents[1] / "inputs" / "XSI05"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

ATV_NEW = 0.15                      # m, stated in the request
MONTH = 30.4375                     # d
MW1, MW2 = (1000.0, 600.0), (1080.0, 500.0)
CL_SEA = 19000.0                    # mg/L chloride of sea water (model salinity 1.0)
CH_LAYERS = 4                       # layers 1-4 = 0 to -6 m
CH_COND_PER_M2 = 0.2                # m2/d per m2 of cell area (silted channel bed)
Q_GALLERY_DROUGHT = 28.0            # m3/d in months 13-24 (16 m3/d otherwise, as delivered)
BOOST_MONTHS = range(12, 24)        # zero-based months 13..24


def load(ws):
    return flopy.mf6.MFSimulation.load(sim_ws=str(ws), exe_name=MF6, verbosity_level=0)


def copy_model(ws):
    ws = Path(ws)
    if ws.exists():
        shutil.rmtree(ws)
    shutil.copytree(INPUTS / "model", ws)
    return ws


def run_sim(sim, ws):
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"MF6 failed in {ws}"
    lst = (Path(ws) / "gwf_rakai.lst").read_text()
    pdis = [abs(float(x)) for x in re.findall(r"PERCENT DISCREPANCY =\s+([-\d.E+]+)", lst)]
    return {"mf6_seconds": round(time.time() - t0, 1), "flow_max_pct_discrepancy": max(pdis)}


def clean(ws):
    for p in Path(ws).glob("*"):
        if p.suffix in (".hds", ".ucn", ".cbc", ".bud", ".grb"):
            p.unlink()


def grid_info(sim):
    gwf = sim.get_model("gwf_rakai")
    mg = gwf.modelgrid
    top, botm = gwf.disv.top.array, gwf.disv.botm.array
    zc = np.vstack([(top + botm[0]) / 2] + [(botm[k - 1] + botm[k]) / 2 for k in range(1, botm.shape[0])])
    gal = [r[0][1] for r in gwf.get_package("GALLERY").stress_period_data.get_data(0)]
    q = [r[1] for r in gwf.get_package("GALLERY").stress_period_data.get_data(0)]
    assert len(gal) == 8 and len(set(q)) == 1            # equal rates: flow-weighted mean = plain mean
    return mg, zc, gal


def lens_depth(c, zc, icell, interpolate=True):
    """Depth (m below mean sea level) of salinity 0.5 in the vertical column of cell icell: linear interpolation
    between cell centres, uppermost crossing.  interpolate=False returns the centre of the first cell at or above 0.5."""
    col = c[:, icell]
    for k in range(len(col) - 1):
        if col[k] < 0.5 <= col[k + 1]:
            if not interpolate:
                return float(-zc[k + 1, icell])
            return float(-(zc[k, icell] + (0.5 - col[k]) / (col[k + 1] - col[k]) * (zc[k + 1, icell] - zc[k, icell])))
    return float("nan")


def stage_today(ws, dsp="ath2_and_atv", atv=ATV_NEW, nstp=None):
    ws = copy_model(ws)
    sim = load(ws)
    gwt = sim.get_model("gwt_rakai")
    if dsp == "ath2_and_atv":       # vertical spreading of horizontally flowing water is ATH2 in MF6; ATV is for vertical flow
        gwt.dsp.ath2 = atv
        gwt.dsp.atv = atv
    elif dsp == "atv_only":         # TRAP: only the input called "atv" is changed
        gwt.dsp.atv = atv
    elif dsp == "delivered":
        pass
    else:
        raise ValueError(dsp)
    if nstp:
        pd = sim.tdis.perioddata.get_data()
        sim.tdis.perioddata = [(float(pd[0][0]), nstp, 1.0)]
    d = run_sim(sim, ws)
    c = flopy.utils.HeadFile(str(ws / "gwt_rakai.ucn"), text="CONCENTRATION").get_data()[:, 0, :]
    h = flopy.utils.HeadFile(str(ws / "gwf_rakai.hds")).get_data()[:, 0, :]
    d.update(head_min_m=float(h.min()), head_max_m=float(h.max()), c_min=float(c.min()), c_max=float(c.max()))
    clean(ws)
    return c, d


def prepare(ws, c0, dsp, atv):
    """Copy of the delivered model with the dispersivity update and a given initial salinity."""
    ws = copy_model(ws)
    sim = load(ws)
    gwt = sim.get_model("gwt_rakai")
    if dsp == "ath2_and_atv":
        gwt.dsp.ath2 = atv
        gwt.dsp.atv = atv
    elif dsp == "atv_only":
        gwt.dsp.atv = atv
    if c0 is not None:
        gwt.ic.strt = c0.reshape(gwt.ic.strt.array.shape)
    return ws, sim


def read_factors():
    rows = list(csv.DictReader(open(INPUTS / "recharge_factor.csv")))
    assert [int(r["month"]) for r in rows] == list(range(1, 61))
    f = np.array([float(r["recharge_factor"]) for r in rows])
    assert np.all(f[24:] == 1.0) and abs(f[:24].mean() - 0.30) < 0.005
    return f


def stage_drought(ws, c0, dsp="ath2_and_atv", atv=ATV_NEW, steps_per_month=1, factors=None, method="periods",
                  gallery_reset=True):
    ws, sim = prepare(ws, c0, dsp, atv)
    gwf, gwt = sim.get_model("gwf_rakai"), sim.get_model("gwt_rakai")
    f = read_factors() if factors is None else factors
    nmon = len(f)
    sim.tdis.nper = nmon
    sim.tdis.perioddata = [(MONTH, steps_per_month, 1.0)] * nmon
    base = gwf.get_package("RCH").stress_period_data.get_data(0)
    if method == "periods":           # one stress period per month, every recharge cell listed again each month
        spd = {}
        for m in range(nmon):
            r = base.copy()
            r["recharge"] = base["recharge"] * f[m]
            spd[m] = r
        gwf.get_package("RCH").stress_period_data.set_data(spd)
    elif method == "timeseries":      # alternative formulation: multiplier column driven by a STEPWISE time series
        gwf.remove_package("RCH")
        rows = [(r["cellid"], float(r["recharge"]), 0.0, "fac") for r in base]
        ts = [(m * MONTH, float(f[m])) for m in range(nmon)] + [(nmon * MONTH, float(f[-1]))]
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rows, auxiliary=["SALINITY", "FACTOR"], auxmultname="FACTOR",
                                pname="RCH", maxbound=len(rows),
                                timeseries={"filename": "rch.ts", "time_series_namerecord": "fac",
                                            "interpolation_methodrecord": "stepwise", "timeseries": ts})
    # gallery: 28 m3/d over the same eight cells in months 13-24, back to the delivered 16 m3/d from month 25
    gal0 = gwf.get_package("GALLERY").stress_period_data.get_data(0)
    assert abs(gal0["q"].sum() + 16.0) < 1e-9
    boost = gal0.copy()
    boost["q"] = -Q_GALLERY_DROUGHT / len(gal0)
    wspd = {0: gal0, BOOST_MONTHS[0]: boost}
    if gallery_reset:                 # a list stays in force until a new PERIOD block replaces it
        wspd[BOOST_MONTHS[-1] + 1] = gal0
    gwf.get_package("GALLERY").stress_period_data.set_data(wspd)
    gwt.remove_package("oc")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt_rakai.ucn", saverecord=[("CONCENTRATION", "LAST")])
    d = run_sim(sim, ws)
    u = flopy.utils.HeadFile(str(ws / "gwt_rakai.ucn"), text="CONCENTRATION")
    t = np.array(u.get_times())
    assert len(t) == nmon and abs(t[-1] - nmon * MONTH) < 1e-6
    cs = [u.get_data(totim=tt)[:, 0, :] for tt in t]
    clean(ws)
    return cs, d


def channel_cells(mg, rule="centre_inside"):
    gj = json.loads((INPUTS / "channel.geojson").read_text())
    poly = shape(gj["features"][0]["geometry"])
    if rule == "centre_inside":
        xc, yc = mg.xcellcenters, mg.ycellcenters
        inside = np.array([poly.contains(Point(x, y)) for x, y in zip(xc, yc)])
        assert inside.sum() == 19
    else:                             # TRAP: every cell touched by the outline (what a plain grid intersection returns)
        from shapely.geometry import Polygon
        inside = np.array([Polygon(mg.verts[iv]).intersects(poly) for iv in mg.iverts])
    return np.where(inside)[0], poly


def stage_channel(ws, c0, dsp="ath2_and_atv", atv=ATV_NEW, years=10, nstp=120, boundary="ghb_density", ssm=True,
                  keep_recharge=False, layers=CH_LAYERS, cell_rule="centre_inside"):
    ws, sim = prepare(ws, c0, dsp, atv)
    gwf, gwt = sim.get_model("gwf_rakai"), sim.get_model("gwt_rakai")
    mg = gwf.modelgrid
    cells, poly = channel_cells(mg, cell_rule)
    from shapely.geometry import Polygon
    verts = mg.verts
    area = np.array([Polygon(verts[iv]).area for iv in mg.iverts])
    sim.tdis.perioddata = [(years * 365.25, nstp, 1.0)]
    if not keep_recharge:
        base = gwf.get_package("RCH").stress_period_data.get_data(0)
        keep = np.array([r["cellid"][1] not in set(cells) for r in base])
        gwf.get_package("RCH").stress_period_data.set_data({0: base[keep]})
    aux = None
    if boundary == "ghb_density":     # sea water: salinity 1.0 (model unit) and DENSITY 1025
        rows = [((k, int(i)), 0.0, CH_COND_PER_M2 * area[i], 1.0, 1025.0) for i in cells for k in range(layers)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=rows, auxiliary=["SALINITY", "DENSITY"], pname="CHANNEL",
                                filename="gwf_rakai.channel.ghb", maxbound=len(rows))
        aux = "SALINITY"
    elif boundary == "ghb_salinity_aux":   # alternative: density from the aux column named like the BUY species
        rows = [((k, int(i)), 0.0, CH_COND_PER_M2 * area[i], 1.0) for i in cells for k in range(layers)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=rows, auxiliary=["SALINITY"], pname="CHANNEL",
                                filename="gwf_rakai.channel.ghb", maxbound=len(rows))
        aux = "SALINITY"
    elif boundary == "ghb_no_density":     # TRAP: aux column named CONCENTRATION; BUY looks for SALINITY or DENSITY
        rows = [((k, int(i)), 0.0, CH_COND_PER_M2 * area[i], 1.0) for i in cells for k in range(layers)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=rows, auxiliary=["CONCENTRATION"], pname="CHANNEL",
                                filename="gwf_rakai.channel.ghb", maxbound=len(rows))
        aux = "CONCENTRATION"
    elif boundary == "chd":                # TRAP: constant head 0 m in the dredged cells
        rows = [((k, int(i)), 0.0, 1.0) for i in cells for k in range(layers)]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=rows, auxiliary=["SALINITY"], pname="CHANNEL",
                                filename="gwf_rakai.channel.chd", maxbound=len(rows))
        aux = "SALINITY"
    if ssm:
        gwt.remove_package("ssm")
        flopy.mf6.ModflowGwtssm(gwt, sources=[("SEA", "AUX", "SALINITY"), ("RCH", "AUX", "SALINITY"), ("CHANNEL", "AUX", aux)])
    d = run_sim(sim, ws)
    c = flopy.utils.HeadFile(str(ws / "gwt_rakai.ucn"), text="CONCENTRATION").get_data()[:, 0, :]
    clean(ws)
    d["channel_cells"] = int(len(cells))
    return c, d


def workflow(ws, dsp="ath2_and_atv", atv=ATV_NEW, start="today", channel_kw=None, drought_kw=None, interpolate=True,
             cl_factor=CL_SEA, today_kw=None):
    ws = Path(ws)
    sim0 = load(INPUTS / "model")
    mg, zc, gal = grid_info(sim0)
    i1, i2 = mg.intersect(*MW1), mg.intersect(*MW2)
    c_today, d0 = stage_today(ws / "today", dsp=dsp, atv=atv, **(today_kw or {}))
    c_start = c_today if start == "today" else None        # None: TRAP, scenarios start from the delivered IC
    cs, d1 = stage_drought(ws / "drought", c_start, dsp=dsp, atv=atv, **(drought_kw or {}))
    c_ch, d2 = stage_channel(ws / "channel", c_start, dsp=dsp, atv=atv, **(channel_kw or {}))
    dep = lambda c, i: lens_depth(c, zc, i, interpolate)  # noqa: E731
    gal_cl = lambda c: float(np.mean(c[0, gal]) * cl_factor)  # noqa: E731
    ans = {"lens_depth_mw1_today_m": dep(c_today, i1),
           "lens_thinning_mw1_drought_m": dep(c_today, i1) - dep(cs[23], i1),
           "lens_depth_mw1_month60_m": dep(cs[59], i1),
           "gallery_chloride_peak_mgL": max(gal_cl(c) for c in cs),
           "gallery_chloride_month60_mgL": gal_cl(cs[59]),
           "lens_thinning_mw2_channel_m": dep(c_today, i2) - dep(c_ch, i2)}
    diag = {"today": d0, "drought": d1, "channel": d2, "mw1_cell_1based": int(i1) + 1, "mw2_cell_1based": int(i2) + 1,
            "gallery_chloride_today_mgL": gal_cl(c_today), "lens_depth_mw2_today_m": dep(c_today, i2),
            "gallery_chloride_month": int(np.argmax([gal_cl(c) for c in cs])) + 1,
            "lens_depth_mw1_by_6_months": [round(dep(c, i1), 3) for c in cs[5::6]],
            "gallery_chloride_by_6_months": [round(gal_cl(c), 1) for c in cs[5::6]]}
    shutil.rmtree(ws, ignore_errors=True)
    return ans, diag


if __name__ == "__main__":
    t0 = time.time()
    ans, diag = workflow(HERE / "run")
    ans = {k: round(v, 3) for k, v in ans.items()}
    diag["workflow_seconds"] = round(time.time() - t0, 1)
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    (HERE / "run_summary.json").write_text(json.dumps({"answer": ans, "diagnostics": diag}, indent=1))
    print(json.dumps(ans))
    print(json.dumps(diag))
