"""XSS16 reference: chloride balance of Marram Slack (pond + dune upland), added to the delivered flow model.

    python model.py            -> runs the reference, writes answer.json, prints the wall time

solve(variant=None, ws=None) loads the delivered simulation from tasks/coverage_94/inputs/XSS16/model with FloPy, makes the two
changes that the accuracy statement of the request needs (daily time steps instead of one step per month, tight
solver closure instead of 0.01 m), adds the transport model (GWT: IC, ADV, DSP, MST, SSM with SPC files, LKT for the
pond, UZT for the unsaturated zone, MVT for the moved seepage water), runs MF6 and reads the six answers.

`variant` switches one thing at a time for the trap, refinement and alternative runs:
  nstp        "daily" (reference) | "delivered" (1 step per month) | integer steps per month | "x2" (2 steps per day)
  ims         "tight" (reference) | "delivered" | dict(outer_dvclose=..., inner_dvclose=..., rclose=...)
  evt         "mixed0" (reference: transpiration removes water only; SPC file with MIXED) | "none" (no SSM entry)
              | "aux" (auxiliary variable 0 with AUX) | "auxmixed" (auxiliary variable 0 with AUXMIXED)
  rain_lkt / rain_uzt / rain_rch   True (reference) | False (rain chloride left at the MF6 default on that inflow)
  rain_input  "periods" (reference: values in the PERIOD blocks) | "ts" (time series / time-array series)
  ghb         True (reference) | False (no concentration for the two general-head boundaries)
  scheme      "upstream" (reference, stated in the request) | "tvd"
  xt3d_off    False (reference: MF6 default) | True
  alh, ath, porosity   2.0, 0.2, 0.30
  cl_tol      closure of the transport solution, mg/L (1e-7)
  dsp_extra   {} (reference) | further DSP entries, e.g. {"alv": 0.0, "ath2": 0.0, "atv": 0.0}
  index_shift 0 (reference) | 1 (report points read one cell number too high: the 0-/1-based slip)
  drn_budget  "both" (reference) | "drn_only" | "mvr_only"   (budget entries added for the seepage key)
  lake_from   "lak" (reference) | "cells" (pond stage / chloride taken from the cells beneath the pond)
  coupling    "exchange" (reference: flow and transport in one simulation) | "fmi" (separate transport simulation
              that reads the flow budget files, with the mover file) | "fmi_nomover" (the same without the mover)
  pkg_budgets False | True (also write the LAK and UZF budget files of the flow model, for verify.py)
  print_all   False | True (print the budget tables of every time step to the listing files, for verify.py)
  mass_unit   "kg" (reference) | "g" (the budget value in model units, mg/L x m3, taken as it is)
  season_shift 0 (reference) | -1 (season changes entered one stress period early: the steady-state day forgotten)
"""
from __future__ import annotations
import json, re, shutil, sys, time
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import BENCH, REF, INPUTS, MF6, scratch, run_mf6, clean_binaries  # noqa: E402
import flopy  # noqa: E402

TID = "XSS16"
HERE = REF / TID
INP = INPUTS / TID

# ---- what the request states ---------------------------------------------------------------------------------
T0 = pd.Timestamp("2021-09-30")                 # model time zero (start of the one-day steady-state period)
POROSITY = 0.30
ALH, ATH = 2.0, 0.2                            # m
CL_POND0 = 95.0                                # mg/L, pond at time zero
CL_UZ0 = 14.0                                  # mg/L, soil water of the unsaturated zone at time zero = rain of the first season
                                               # (inert in MF6: the steady-state day leaves no mobile soil water; 0 or 300 give the same keys)
CL_EAST, CL_WEST = 42.0, 160.0                 # mg/L, water entering through the east / west regional boundary
PZ = {"p1": (156.0, 205.5), "p2": (410.5, 153.0)}     # piezometers (x, y), m
T_STAGE = pd.Timestamp("2022-08-31")           # pond stage at the end of this day
T_CL1, T_CL2 = pd.Timestamp("2022-09-30"), pd.Timestamp("2023-09-30")
WY = (pd.Timestamp("2022-10-01"), pd.Timestamp("2023-09-30"))   # water year 2023
KEYS = ["pond_stage_2022_08_31_m", "pond_chloride_2022_09_30_mg_per_L", "pond_chloride_2023_09_30_mg_per_L",
        "gw_chloride_p1_2023_09_30_mg_per_L", "gw_chloride_p2_2023_09_30_mg_per_L", "seepage_chloride_wy2023_kg"]
TOL = {KEYS[0]: ["abs", 0.01], KEYS[1]: ["rel", 0.03], KEYS[2]: ["rel", 0.03], KEYS[3]: ["rel", 0.03],
       KEYS[4]: ["rel", 0.03], KEYS[5]: ["rel", 0.03]}
MONTH_END = np.cumsum([1] + [31, 30, 31, 31, 28, 31, 30, 31, 30, 31, 31, 30] * 2)   # model time at the end of each period


def t_end_of(day: pd.Timestamp) -> float:
    """Model time (days) at the end of a calendar day."""
    return float((day - T0).days + 1)


assert t_end_of(T_STAGE) == 336.0 and t_end_of(T_CL1) == 366.0 and t_end_of(T_CL2) == 731.0
assert t_end_of(WY[0]) - 1.0 == 366.0            # the water year starts where September 2022 ends


def period_of(t: float) -> int:
    """1-based stress period that ends at model time t."""
    k = int(np.argmin(abs(MONTH_END - t)))
    assert abs(MONTH_END[k] - t) < 1e-6, t
    return k + 1


def season_values(lengths):
    """Rain chloride (mg/L) per stress period (0-based) from rain_chloride.csv. Every period lies inside one season;
    the steady-state day (30 Sep 2021) takes the value of the first season, as the request says."""
    df = pd.read_csv(INP / "rain_chloride.csv", parse_dates=["season_start", "season_end"])
    assert len(df) == 8
    out, t = [], 0.0
    for kper, plen in enumerate(lengths):
        first, last = T0 + pd.Timedelta(days=t), T0 + pd.Timedelta(days=t + plen - 1)
        if kper == 0:
            c = float(df.chloride_mg_per_L.iloc[0])
        else:
            row = df[(df.season_start <= first) & (df.season_end >= last)]
            assert len(row) == 1, (first, last)
            c = float(row.chloride_mg_per_L.iloc[0])
        out.append(c)
        t += plen
    return out


def cell_polygons(gwf):
    verts = np.array([(v[1], v[2]) for v in gwf.disv.vertices.array])
    return [verts[[int(i) for i in list(c)[4:4 + int(c[3])]]] for c in gwf.disv.cell2d.array]


def locate(gwf, x, y) -> int:
    """0-based cell (icell2d - 1) whose polygon contains the point (x, y)."""
    from matplotlib.path import Path as MPath
    hits = [i for i, p in enumerate(cell_polygons(gwf)) if MPath(p).contains_point((x, y))]
    assert len(hits) == 1, (x, y, hits)
    return hits[0]


def listing_cumulative(lst: Path, package: str) -> dict:
    """{stress period: {entry: cumulative OUT}} of one package, from the budget tables that a GWT (or GWF) listing
    file prints at the last step of every stress period."""
    out = {}
    txt = Path(lst).read_text()
    for m in re.finditer(r"BUDGET FOR ENTIRE MODEL AT END OF TIME STEP\s+(\d+), STRESS PERIOD\s+(\d+)\n(.*?)PERCENT DISCREPANCY",
                         txt, re.S):
        body = m.group(3)
        if "PACKAGE NAME" not in body:
            continue
        d = {}
        for line in body[body.index("OUT:"):].splitlines():
            mm = re.match(r"\s*([A-Z\-]+) =\s+(\S+)\s+[A-Z\-]+ =\s+\S+\s+(\S+)", line)
            if mm and mm.group(3) == package:
                d[mm.group(1)] = float(mm.group(2))
        out[int(m.group(2))] = d
    return out


def solve(variant=None, ws=None) -> dict:
    v = dict(nstp="daily", ims="tight", evt="mixed0", rain_lkt=True, rain_uzt=True, rain_rch=True, rain_input="periods",
             ghb=True, scheme="upstream", xt3d_off=False, alh=ALH, ath=ATH, porosity=POROSITY, cl_tol=1e-7,
             index_shift=0, drn_budget="both", lake_from="lak", coupling="exchange", pkg_budgets=False, dsp_extra={},
             print_all=False, mass_unit="kg", season_shift=0)
    unknown = set(variant or {}) - set(v)
    assert not unknown, unknown
    v.update(variant or {})
    ws = Path(ws) if ws else scratch(TID, "ref")
    if ws.exists():
        shutil.rmtree(ws)
    shutil.copytree(INP / "model", ws)
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), exe_name=str(MF6), verbosity_level=0)
    gwf = sim.get_model("marram")
    ncpl = int(gwf.disv.ncpl.get_data())
    assert ncpl == 1110 and int(gwf.disv.nlay.get_data()) == 1
    assert str(sim.tdis.start_date_time.get_data()).lower().startswith("2021-09-30")
    for pname, ftype in (("pond", "lak"), ("upland", "uzf"), ("fringe_rain", "rcha"), ("phreat", "evta"), ("seep", "drn"),
                         ("ghb_east", "ghb"), ("ghb_west", "ghb")):
        assert gwf.get_package(pname).package_type == ftype, pname

    # ---- time steps: the delivered model has one step per month
    pd_ = [list(r) for r in sim.tdis.perioddata.array]
    lengths = [float(r[0]) for r in pd_]
    assert len(lengths) == 25 and lengths[0] == 1.0 and abs(sum(lengths) - 731.0) < 1e-9
    assert np.allclose(np.cumsum(lengths), MONTH_END)
    for k in range(1, len(pd_)):
        if v["nstp"] == "daily":
            pd_[k][1] = int(round(lengths[k]))
        elif v["nstp"] == "x2":
            pd_[k][1] = 2 * int(round(lengths[k]))
        elif v["nstp"] != "delivered":
            pd_[k][1] = int(v["nstp"])
    sim.tdis.perioddata = [tuple(r) for r in pd_]

    # ---- flow solver: the delivered closure is 0.01 m (outer and inner) and 1 m3/d
    if v["ims"] != "delivered":
        o = dict(outer_dvclose=1e-7, inner_dvclose=1e-8, rclose=1e-5)
        if isinstance(v["ims"], dict):
            o.update(v["ims"])
        ims = sim.get_package("ims")
        ims.outer_dvclose = o["outer_dvclose"]
        ims.inner_dvclose = o["inner_dvclose"]
        ims.rcloserecord = o["rclose"]
        ims.outer_maximum = 2000
        ims.inner_maximum = 500
        ims.complexity = None

    # ---- output of the flow model at every step
    gwf.remove_package("oc")
    prt = "all" if v["print_all"] else "last"
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="marram.hds", budget_filerecord="marram.cbc",
                           saverecord=[("head", "all"), ("budget", "all")], printrecord=[("budget", prt)])
    sep = v["coupling"] != "exchange"
    if sep or v["pkg_budgets"]:   # budget files of the advanced packages (needed by a separate transport run)
        gwf.get_package("pond").budget_filerecord = "marram.pond.bud"
        gwf.get_package("upland").budget_filerecord = "marram.upland.bud"
        gwf.get_package("mvr").budget_filerecord = "marram.mvr.bud"
    if sep:
        gwf.npf.save_saturation = True
        gwf.npf.save_specific_discharge = True

    # ---- transpiration concentration through an auxiliary variable (alternative and trap runs only)
    if v["evt"] in ("aux", "auxmixed"):
        evt = gwf.get_package("phreat")
        cover = evt.aux.get_data()[0][0].copy()
        evt.auxiliary = ["cover", "chloride"]
        evt.aux = {0: [cover, np.zeros_like(cover)]}

    # ---- the transport model
    if sep:
        sim.write_simulation(silent=True)
        run_mf6(ws)
        ws_t = ws / "transport"
        ws_t.mkdir()
        simt = flopy.mf6.MFSimulation(sim_name="cl", sim_ws=str(ws_t), exe_name=str(MF6))
        flopy.mf6.ModflowTdis(simt, nper=len(pd_), perioddata=[tuple(r) for r in pd_], time_units="days",
                              start_date_time="2021-09-30T00:00:00")
    else:
        simt, ws_t = sim, ws
    imst = flopy.mf6.ModflowIms(simt, pname="ims_cl", filename="cl.ims", print_option="summary", outer_dvclose=v["cl_tol"],
                                outer_maximum=200, inner_maximum=300, inner_dvclose=v["cl_tol"] / 10,
                                rcloserecord=v["cl_tol"] * 10, linear_acceleration="bicgstab")
    gwt = flopy.mf6.ModflowGwt(simt, modelname="cl", save_flows=True)
    simt.register_ims_package(imst, ["cl"])
    flopy.mf6.ModflowGwtdisv(gwt, length_units="meters", nlay=1, ncpl=ncpl, nvert=gwf.disv.nvert.get_data(),
                             top=gwf.disv.top.array, botm=gwf.disv.botm.array,
                             vertices=[tuple(r) for r in gwf.disv.vertices.array],
                             cell2d=[tuple(x for x in r if x is not None) for r in gwf.disv.cell2d.array])
    ic = pd.read_csv(INP / "initial_chloride.csv")
    assert len(ic) == ncpl and sorted(ic.icell2d) == list(range(1, ncpl + 1))
    strt = np.zeros(ncpl)
    strt[ic.icell2d.values - 1] = ic.chloride_mg_per_L.values          # icell2d of the file is 1-based
    flopy.mf6.ModflowGwtic(gwt, strt=strt.reshape(1, ncpl))
    flopy.mf6.ModflowGwtadv(gwt, scheme=v["scheme"])
    flopy.mf6.ModflowGwtdsp(gwt, alh=v["alh"], ath1=v["ath"], diffc=0.0, xt3d_off=v["xt3d_off"] or None, **v["dsp_extra"])
    flopy.mf6.ModflowGwtmst(gwt, porosity=v["porosity"])
    crain = season_values(lengths)
    change = [k for k in range(len(crain)) if k == 0 or crain[k] != crain[k - 1]]
    assert len(change) == 8 and change[0] == 0 and change[1] == 4      # Jan 2022 is stress period 5
    assert abs(crain[0] - CL_UZ0) < 1e-12, "CL_UZ0 must equal the rain chloride of the first season"
    if v["season_shift"]:                                               # trap-type check only
        crain = crain[-v["season_shift"]:] + [crain[-1]] * (-v["season_shift"])
        change = [k for k in range(len(crain)) if k == 0 or crain[k] != crain[k - 1]]
    use_ts = v["rain_input"] == "ts"
    ts_t = [0.0] + [float(MONTH_END[k - 1]) for k in change[1:]] + [731.0]
    ts_c = [crain[k] for k in change] + [crain[change[-1]]]
    ts = dict(timeseries=list(zip(ts_t, ts_c)), time_series_namerecord="raincl", interpolation_methodrecord="stepwise")

    # SSM: concentrations of the ordinary boundary packages through SPC files
    fileinput, sources = [], []
    if v["ghb"]:
        for pname, c in (("ghb_east", CL_EAST), ("ghb_west", CL_WEST)):
            nb = len(gwf.get_package(pname).stress_period_data.get_data()[0])
            (ws_t / f"cl.{pname}.spc").write_text(
                f"BEGIN dimensions\n  MAXBOUND {nb}\nEND dimensions\n\nBEGIN period 1\n" +
                "".join(f"  {i + 1} CONCENTRATION {c}\n" for i in range(nb)) + "END period\n")
            fileinput.append((pname, f"cl.{pname}.spc"))
    if v["rain_rch"]:
        if use_ts:
            tas = "BEGIN attributes\n  NAME raincl\n  METHOD stepwise\nEND attributes\n"
            for a, b in zip(ts_t, ts_c):
                tas += f"\nBEGIN time {a}\n  CONSTANT {b}\nEND time\n"
            (ws_t / "cl.rain.tas").write_text(tas)
            txt = ("BEGIN options\n  READASARRAYS\n  TAS6 FILEIN cl.rain.tas\nEND options\n\nBEGIN period 1\n"
                   "  CONCENTRATION TIMEARRAYSERIES raincl\nEND period\n")
        else:
            txt = "BEGIN options\n  READASARRAYS\nEND options\n"
            for k in change:
                txt += f"\nBEGIN period {k + 1}\n  CONCENTRATION\n    CONSTANT {crain[k]}\nEND period\n"
        (ws_t / "cl.fringe_rain.spc").write_text(txt)
        fileinput.append(("fringe_rain", "cl.fringe_rain.spc"))
    if v["evt"] == "mixed0":
        (ws_t / "cl.phreat.spc").write_text("BEGIN options\n  READASARRAYS\nEND options\n\nBEGIN period 1\n  CONCENTRATION\n"
                                            "    CONSTANT 0.0\nEND period\n")
        fileinput.append(("phreat", "cl.phreat.spc", "MIXED"))
    elif v["evt"] == "aux":
        sources.append(("phreat", "AUX", "chloride"))
    elif v["evt"] == "auxmixed":
        sources.append(("phreat", "AUXMIXED", "chloride"))
    flopy.mf6.ModflowGwtssm(gwt, sources=sources or None, fileinput=fileinput or None)

    # LKT: the pond. Evaporation is left at the MF6 default (concentration 0: water only).
    lper = None
    if v["rain_lkt"]:
        lper = {0: [(0, "RAINFALL", "raincl")]} if use_ts else {k: [(0, "RAINFALL", crain[k])] for k in change}
    flopy.mf6.ModflowGwtlkt(gwt, pname="pond", filename="cl.lkt", flow_package_name="pond", packagedata=[(0, CL_POND0)],
                            lakeperioddata=lper, save_flows=True, budget_filerecord="cl.pond.bud",
                            concentration_filerecord="cl.pond.ucn",
                            timeseries=dict(ts, filename="cl.lkt.ts") if (use_ts and v["rain_lkt"]) else None,
                            observations={"cl.pond.obs.csv": [("pond_cl", "concentration", (0,)),
                                                              ("pond_frommvr", "from-mvr", (0,))]})
    # UZT: the unsaturated zone of the upland. UZET is left at the MF6 default (concentration 0: water only).
    nuz = int(gwf.get_package("upland").nuzfcells.get_data())
    uper = None
    if v["rain_uzt"]:
        uper = ({0: [(j, "INFILTRATION", "raincl") for j in range(nuz)]} if use_ts
                else {k: [(j, "INFILTRATION", crain[k]) for j in range(nuz)] for k in change})
    flopy.mf6.ModflowGwtuzt(gwt, pname="upland", filename="cl.uzt", flow_package_name="upland",
                            packagedata=[(j, CL_UZ0) for j in range(nuz)], uztperioddata=uper, save_flows=True,
                            budget_filerecord="cl.upland.bud", concentration_filerecord="cl.upland.ucn",
                            timeseries=dict(ts, filename="cl.uzt.ts") if (use_ts and v["rain_uzt"]) else None)
    if v["coupling"] == "exchange":
        flopy.mf6.ModflowGwtmvt(gwt, budget_filerecord="cl.mvt.bud")
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="marram", exgmnameb="cl", filename="marram.gwfgwt")
    else:
        pdl = [("GWFHEAD", "../marram.hds"), ("GWFBUDGET", "../marram.cbc"), ("pond", "../marram.pond.bud"),
               ("upland", "../marram.upland.bud")]
        if v["coupling"] == "fmi":
            pdl.append(("GWFMOVER", "../marram.mvr.bud"))
            flopy.mf6.ModflowGwtmvt(gwt, budget_filerecord="cl.mvt.bud")
        flopy.mf6.ModflowGwtfmi(gwt, packagedata=pdl)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="cl.ucn", budget_filerecord="cl.cbc",
                           saverecord=[("concentration", "all"), ("budget", "last")], printrecord=[("budget", prt)])
    simt.write_simulation(silent=True)
    secs = run_mf6(ws_t)

    ans = extract(ws, ws_t, gwf, v)
    ans["_runtime_s"] = secs
    return ans


def extract(ws, ws_t, gwf, v) -> dict:
    ncpl = int(gwf.disv.ncpl.get_data())
    st = pd.read_csv(ws / "marram.pond.obs.csv")        # the lake observation file of the delivered model
    cl = pd.read_csv(ws_t / "cl.pond.obs.csv")
    ucn = flopy.utils.HeadFile(ws_t / "cl.ucn", text="CONCENTRATION")
    times = np.array(ucn.get_times())

    def conc(t):
        i0 = int(np.searchsorted(times, t - 1e-9))
        if abs(times[i0] - t) < 1e-6:
            return ucn.get_data(totim=times[i0]).reshape(ncpl)
        a, b = times[i0 - 1], times[i0]
        w = (t - a) / (b - a)
        return (1 - w) * ucn.get_data(totim=a).reshape(ncpl) + w * ucn.get_data(totim=b).reshape(ncpl)

    ans = {}
    if v["lake_from"] == "lak":
        ans[KEYS[0]] = float(np.interp(t_end_of(T_STAGE), st.time, st.POND_STAGE))
        ans[KEYS[1]] = float(np.interp(t_end_of(T_CL1), cl.time, cl.POND_CL))
        ans[KEYS[2]] = float(np.interp(t_end_of(T_CL2), cl.time, cl.POND_CL))
    else:   # trap run: the cells beneath the pond instead of the pond itself (area-weighted mean)
        pond_cells = [int(r[2][1]) for r in gwf.get_package("pond").connectiondata.array]
        area = np.array([0.5 * abs(np.dot(p[:, 0], np.roll(p[:, 1], 1)) - np.dot(p[:, 1], np.roll(p[:, 0], 1)))
                         for p in cell_polygons(gwf)])[pond_cells]
        hds = flopy.utils.HeadFile(ws / "marram.hds")
        ht = np.array(hds.get_times())
        hh = hds.get_data(totim=ht[np.argmin(abs(ht - t_end_of(T_STAGE)))]).reshape(ncpl)
        ans[KEYS[0]] = float(np.average(hh[pond_cells], weights=area))
        ans[KEYS[1]] = float(np.average(conc(t_end_of(T_CL1))[pond_cells], weights=area))
        ans[KEYS[2]] = float(np.average(conc(t_end_of(T_CL2))[pond_cells], weights=area))
    c_end = conc(t_end_of(T_CL2))
    for name, key in (("p1", KEYS[3]), ("p2", KEYS[4])):
        ans[key] = float(c_end[locate(gwf, *PZ[name]) + int(v["index_shift"])])
    # Chloride that left the groundwater through the seepage-zone drains in water year 2023: both entries of the drain
    # package in the transport budget (DRN = the part that leaves the site, DRN-TO-MVR = the part the mover takes to
    # the pond); cumulative values of the listing file at the end of 30 Sep 2022 and of 30 Sep 2023.
    cum = listing_cumulative(ws_t / "cl.lst", "SSM_SEEP")
    k1, k2 = period_of(t_end_of(WY[0]) - 1.0), period_of(t_end_of(WY[1]))
    assert (k1, k2) == (13, 25)
    mass = {tag: cum[k2][tag] - cum[k1][tag] for tag in ("DRN", "DRN-TO-MVR")}
    tot = {"both": mass["DRN"] + mass["DRN-TO-MVR"], "drn_only": mass["DRN"], "mvr_only": mass["DRN-TO-MVR"]}[v["drn_budget"]]
    ans[KEYS[5]] = tot / (1000.0 if v["mass_unit"] == "kg" else 1.0)          # mg/L x m3 = g  ->  kg
    return ans


if __name__ == "__main__":
    t0 = time.time()
    a = solve()
    wall = time.time() - t0
    out = {k: a[k] for k in KEYS}
    (HERE / "answer.json").write_text(json.dumps(out, indent=1))
    (HERE / "runtime.json").write_text(json.dumps({"wall_s": round(wall, 1), "mf6_s": round(a["_runtime_s"], 1)}))
    print(json.dumps(out, indent=1))
    print(f"wall time {wall:.1f} s (MF6 run {a['_runtime_s']:.1f} s)")
