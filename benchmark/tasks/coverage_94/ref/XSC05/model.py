"""XSC05 reference: Cinder Lake basin, average climate against a five-year drought, with and without a cut of the
irrigation diversion; search for the cut that would keep the lake above a stage limit (it does not exist).

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Reads inputs/XSC05 (provided model, drought_recharge_q1..4.txt, drought_climate.csv), writes answer.json.

What the reference does with the provided model:
 1. lake outlet: SPECIFIED release (the removed culvert) -> WEIR with crest 4196.0 ft and width 8 ft, and
    LENGTH_CONVERSION 3.28081 / TIME_CONVERSION 86400 in the LAK options (MF6 evaluates the weir formula in metres and
    seconds);
 2. diversion: priority FRACTION (planted setting) -> UPTO with the water right of 3 cfs in quarters 2 and 3, 0 in
    quarters 1 and 4, in every run; diversion cut: the right multiplied by (1 - cut);
 3. drought: recharge TAS rebuilt from the four text arrays (inches per quarter -> ft/d, zero outside the basin and on
    the lake bed as in the model's own arrays, repeated for the 20 quarters); creek inflow and its TDS (SFT), lake
    rainfall and lake evaporation from drought_climate.csv;
 4. lake stage and lake TDS from the LAK / LKT output files; creek water reaching the lake from the SFR budget term
    TO-MVR of the last creek reach; seepage from the LAK budget term GWF.
"""
from __future__ import annotations
import csv, json, shutil, tempfile, time, warnings
from pathlib import Path
import numpy as np
import flopy

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
INP = HERE.parent.parent / "inputs" / "XSC05"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
CFS, QTR, NQ, ACFT = 86400.0, 91.25, 20, 43560.0
SILL, SILL_W = 4196.0, 8.0
STAGE_LIMIT = 4195.5
RIGHT_CFS = [0.0, 3.0, 3.0, 0.0]          # water right by quarter (1 April to 30 September)
CANAL_REACH, DIV_REACH = 20, 5
LAST_CREEK_REACH = 19          # reach 20 (0-based 19) hands its water to the lake through the mover


def read_drought():
    arrs = [np.loadtxt(INP / f"drought_recharge_q{q}.txt") for q in (1, 2, 3, 4)]
    clim = list(csv.DictReader(open(INP / "drought_climate.csv")))
    assert all(a.shape == (36, 30) for a in arrs) and [int(r["quarter"]) for r in clim] == [1, 2, 3, 4]
    return arrs, clim


def build(ws, drought=False, cut=0.0, outlet="weir", lak_conv=True, rch_factor=1.0 / 12.0 / QTR, mask_lake=True,
          cfs=CFS, in_per_qtr=1.0 / 12.0 / QTR, steps=3, keep_rch_conc=True, drought_first_year_only=False,
          diversion="upto", creek_tds=True):
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), verbosity_level=0, exe_name=MF6)
    sim.set_sim_path(str(ws))
    gwf = sim.get_model("gwf")
    idomain = gwf.dis.idomain.get_data()
    active = idomain[0] > 0
    lak = gwf.get_package("lak")
    lake_cells = [tuple(r["cellid"])[1:] for r in lak.connectiondata.get_data()]
    assert len(lake_cells) == 51 and int(active.sum()) == 912
    if steps != 3:
        sim.tdis.perioddata = [(QTR, steps, 1.0)] * NQ
    # --- 1. lake outlet as a weir
    lpd = lak.perioddata.get_data()
    if outlet == "weir":
        lak.outlets = [[0, 0, -1, "WEIR", SILL, SILL_W, 0.0, 0.0]]
        if lak_conv:
            lak.length_conversion = 3.28081
            lak.time_conversion = 86400.0
        new = {}
        for q in range(NQ):
            rows = [list(r) for r in lpd[q] if str(r[1]).lower() != "rate"]
            new[q] = rows
        lpd = new
    else:
        lpd = {q: [list(r) for r in lpd[q]] for q in range(NQ)}
    sfr = gwf.get_package("sfr")
    spd = {q: [list(r) for r in sfr.perioddata.get_data()[q]] for q in range(NQ)}
    if drought:
        arrs, clim = read_drought()
        # --- 2a. recharge time-array series (stepwise, one array per quarter, repeating)
        lakemask = np.zeros_like(active)
        for (i, j) in lake_cells:
            lakemask[i, j] = True
        tas = {}
        for q in range(NQ + 1):
            a = arrs[q % 4] * rch_factor
            a = np.where(active, a, 0.0)
            if mask_lake:
                a = np.where(lakemask, 0.0, a)
            tas[q * QTR] = a
        rch_old = gwf.get_package("rch")
        aux = rch_old.aux.get_data()
        crch = aux[0] if isinstance(aux, dict) else aux
        crch = np.array(crch).reshape(36, 30)
        gwf.remove_package("rch")
        kw = dict(auxiliary=["CONCENTRATION"], aux=[crch]) if keep_rch_conc else {}
        rch = flopy.mf6.ModflowGwfrcha(gwf, recharge="TIMEARRAYSERIES rch_qtr", pname="rch", **kw)
        rch.tas.initialize(filename="gwf.rch.tas", tas_array=tas, time_series_namerecord="rch_qtr",
                           interpolation_methodrecord="stepwise")
        # --- 2b. creek inflow, lake rainfall and evaporation
        for q in range(NQ):
            if drought_first_year_only and q >= 4:
                continue
            c = clim[q % 4]
            for r in spd[q]:
                if str(r[1]).lower() == "inflow":
                    r[2] = float(c["creek_inflow_cfs"]) * cfs
            for r in lpd[q]:
                if str(r[1]).lower() == "rainfall":
                    r[2] = float(c["lake_rainfall_in_per_quarter"]) * in_per_qtr
                if str(r[1]).lower() == "evaporation":
                    r[2] = float(c["lake_evaporation_in_per_quarter"]) * in_per_qtr
        if creek_tds:
            gwt = sim.get_model("gwt")
            sft = gwt.get_package("sft")
            sft.reachperioddata = {q: [[0, "inflow", float(clim[q % 4]["creek_tds_mg_per_L"])]] for q in range(NQ)}
    # --- 3. diversion: water right as UPTO (the provided file uses FRACTION), and the cut
    dv = sfr.diversions.get_data()
    assert str(dv[0][3]).upper() == "FRACTION" and int(dv[0][0]) == DIV_REACH and int(dv[0][2]) == CANAL_REACH
    if diversion == "upto":
        sfr.diversions = [[DIV_REACH, 0, CANAL_REACH, "UPTO"]]
    for q in range(NQ):
        for r in spd[q]:
            if str(r[1]).lower() == "diversion":
                if diversion == "upto":
                    r[3] = RIGHT_CFS[q % 4] * cfs * (1.0 - cut)
                else:                                   # trap: the fraction of the provided file kept (and scaled for the cut)
                    r[3] = float(r[3]) * (1.0 - cut)
    sfr.perioddata = spd
    lak.perioddata = lpd
    return sim, dict(lake_cells=lake_cells)


def run_case(name="x", **kw):
    ws = Path(tempfile.mkdtemp(prefix=f"xsc05_{name}_", dir=str(HERE)))
    try:
        sim, info = build(ws, **kw)
        sim.write_simulation(silent=True)
        ok, buf = sim.run_simulation(silent=True, report=True)
        if not ok:
            raise RuntimeError("MF6 failed: " + " ".join(buf[-6:]))
        sf = flopy.utils.HeadFile(ws / "gwf.lak.stg", text="STAGE")
        stage = sf.get_alldata()[:, 0, 0, 0]; times = np.array(sf.get_times()); sf.close()
        cf = flopy.utils.HeadFile(ws / "gwt.lkt.ucn", text="CONCENTRATION")
        ctimes = cf.get_times()
        clake = cf.get_alldata()[:, 0, 0, 0]; cf.close()
        dt = np.diff(np.concatenate([[0.0], times]))
        sb = flopy.utils.CellBudgetFile(ws / "gwf.sfr.bud", precision="double")
        lb = flopy.utils.CellBudgetFile(ws / "gwf.lak.bud", precision="double")
        tomvr = np.array([-sb.get_data(text="TO-MVR", totim=t)[0]["q"][LAST_CREEK_REACH] for t in times])
        ext = np.array([-sb.get_data(text="EXT-OUTFLOW", totim=t)[0]["q"] for t in times])
        seep = np.array([lb.get_data(text="GWF", totim=t)[0]["q"].sum() for t in times])
        evap = np.array([lb.get_data(text="EVAPORATION", totim=t)[0]["q"].sum() for t in times])
        rain = np.array([lb.get_data(text="RAINFALL", totim=t)[0]["q"].sum() for t in times])
        lout = np.array([lb.get_data(text="TO-MVR", totim=t)[0]["q"].sum() for t in times])
        stor = np.array([lb.get_data(text="STORAGE", totim=t)[0]["q"].sum() for t in times])
        hf = flopy.utils.HeadFile(ws / "gwf.hds")
        h = hf.get_data(totim=times[-1]); hf.close()
        uf = flopy.utils.HeadFile(ws / "gwt.ucn", text="CONCENTRATION")
        cg = uf.get_data(totim=uf.get_times()[-1]); uf.close()
        sb.close(); lb.close()
        ic, jc = info["lake_cells"][len(info["lake_cells"]) // 2]
        lstf = (ws / "gwf.lst").read_text().splitlines()
        lstt = (ws / "gwt.lst").read_text().splitlines()
        res = dict(stage_end=float(stage[-1]), stage_min=float(stage.min()), tds_end=float(clake[-1]),
                   creek_to_lake_acft=float((tomvr * dt).sum() / ACFT), seep_acft=float((seep * dt).sum() / ACFT),
                   outflow_end_cfs=float(ext[-1, -1] / CFS), basin_out_acft=float((ext[:, -1] * dt).sum() / ACFT),
                   canal_acft=float((ext[:, CANAL_REACH] * dt).sum() / ACFT),
                   creek_ext_outflow_acft=float((ext[:, LAST_CREEK_REACH] * dt).sum() / ACFT),
                   evap_acft=float((-evap * dt).sum() / ACFT), rain_acft=float((rain * dt).sum() / ACFT),
                   lake_out_acft=float((-lout * dt).sum() / ACFT), dstor_acft=float((-stor * dt).sum() / ACFT),
                   head_under_lake=float(h[0, ic, jc]), conc_under_lake=float(cg[0, ic, jc]),
                   stage=stage, times=times, tds=clake,
                   disc_flow=max(abs(float(x.split()[-1])) for x in lstf if "PERCENT DISCREPANCY" in x),
                   disc_mass=max(abs(float(x.split()[-1])) for x in lstt if "PERCENT DISCREPANCY" in x),
                   hmin=float(h[h < 1e20].min()))
        return res
    finally:
        shutil.rmtree(ws, ignore_errors=True)


def run(search=True, **kw):
    b = run_case("base", drought=False, **{k: v for k, v in kw.items() if k in ("outlet", "lak_conv", "steps", "cfs", "diversion")})
    d = run_case("drought", drought=True, **kw)
    c = run_case("cut50", drought=True, cut=0.5, **kw)
    ans = {
        "stage_base_end_ft": b["stage_end"],
        "stage_drop_drought_ft": b["stage_end"] - d["stage_end"],
        "stage_gain_cut_ft": c["stage_end"] - d["stage_end"],
        "lake_tds_rise_mgL": d["tds_end"] - b["tds_end"],
        "creek_to_lake_change_acft": d["creek_to_lake_acft"] - b["creek_to_lake_acft"],
        "diverted_change_acft": d["canal_acft"] - b["canal_acft"],
        "min_cut_pct": None,
    }
    extra = dict(base=b, drought=d, cut50=c)
    if search:
        # the lowest lake stage of the drought rises with the cut; if even a full cut (no diversion at all) leaves it
        # below the limit, no cut meets the requirement
        mins = {}
        for cut in (0.0, 0.5, 1.0):
            r = c if cut == 0.5 else (d if cut == 0.0 else run_case("cut100", drought=True, cut=1.0, **kw))
            mins[cut] = r["stage_min"]
        extra["min_stage_by_cut"] = mins
        extra["monotone"] = bool(mins[0.0] <= mins[0.5] <= mins[1.0])
        if not kw:
            assert extra["monotone"]
        if mins[1.0] >= STAGE_LIMIT:
            for pct in range(0, 101, 10):
                r = run_case(f"cut{pct}", drought=True, cut=pct / 100.0, **kw)
                if r["stage_min"] >= STAGE_LIMIT:
                    ans["min_cut_pct"] = float(pct)
                    break
    return ans, extra


if __name__ == "__main__":
    t0 = time.time()
    ans, extra = run()
    for k in ("base", "drought", "cut50"):
        print(k, {a: (round(v, 3)) for a, v in extra[k].items() if isinstance(v, float)})
        print("   stage by quarter end:", np.round(extra[k]["stage"][2::3], 2))
        print("   lake TDS by quarter end:", np.round(extra[k]["tds"][2::3], 0))
    print("lowest stage of the drought by cut:", extra["min_stage_by_cut"], "limit", STAGE_LIMIT)
    print(json.dumps(ans, indent=1))
    print("runtime_s", round(time.time() - t0, 1))
    (HERE / "answer.json").write_text(json.dumps({k: (None if v is None else round(v, 4)) for k, v in ans.items()}, indent=1))
