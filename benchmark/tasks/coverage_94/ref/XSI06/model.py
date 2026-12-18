"""XSI06 reference: ten-year forecast for the Harlow Point wellfield with the delivered 3-D model (MAW + MWT, BUY):
monthly pumping plan, new well PW-4, PW-3 sealed, Marsh Creek tidal (brackish) below the weir from January 2027.

    python model.py        loads tasks/coverage_94/inputs/XSI06/model, applies the changes, runs, writes answer.json
run(ws, **opt) is reused by verify.py and traps/run_traps.py.
"""
import csv
import json
import re
import shutil
import time
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parents[1] / "inputs" / "XSI06"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

MONTH = 365.25 / 12.0                 # d (every month of the plan has this length)
NMON = 120
CL_CREEK_FRESH, CL_CREEK_TIDAL = 30.0, 9500.0      # mg/L
X_WEIR = 900.0                        # m: the creek is tidal west of the weir
M_TIDAL = 24                          # zero-based month index of January 2027
LIMIT = 250.0


def read_plan():
    rows = list(csv.DictReader(open(INPUTS / "pumping_plan.csv")))
    assert len(rows) == NMON and rows[0]["month"] == "2025-01" and rows[-1]["month"] == "2034-12"
    plan = {}
    for w in ("PW-1", "PW-2", "PW-3", "PW-4"):
        v = [r[f"{w}_ML"] for r in rows]
        plan[w] = [None if s.strip() == "" else float(s) * 1000.0 / MONTH for s in v]       # ML per month -> m3/d
    assert all(q is None for q in plan["PW-3"][60:]) and all(q is not None for q in plan["PW-3"][:60])
    assert all(q is None for q in plan["PW-4"][:36]) and all(q is not None for q in plan["PW-4"][36:])
    return plan


def read_wells(correct=True):
    w = {r["well"]: r for r in csv.DictReader(open(INPUTS / "wells.csv"))}
    e, n = float(w["PW-4"]["easting_m"]), float(w["PW-4"]["northing_m"])
    assert (e, n) == (425.0, 1375.0)          # as listed: the northing is outside the 1,200 m model area
    # the request puts PW-4 about 550 m east of PW-2 (825, 575): the two columns are swapped -> (1375, 425)
    pw4 = (n, e) if correct else (e, n)
    ow5 = (float(w["OW-5"]["easting_m"]), float(w["OW-5"]["northing_m"]))
    return pw4, ow5, w


def build(ws, pw4="corrected", pw3_after_2029="inactive", creek="aux_ssm", creek_blocks="all_reaches", creek_aux="CHLORIDE",
          pw4_before_2028="inactive",
          steps_per_month=1, plan_mode="monthly", ml_factor=1000.0):
    ws = Path(ws)
    shutil.rmtree(ws, ignore_errors=True)
    shutil.copytree(INPUTS / "model", ws, dirs_exist_ok=True)
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), exe_name=MF6, verbosity_level=0)
    gwf, gwt = sim.get_model("gwf_hp"), sim.get_model("gwt_hp")
    mg = gwf.modelgrid
    idomain = gwf.dis.idomain.array
    nlay, nrow, ncol = idomain.shape
    plan = read_plan()
    if ml_factor != 1000.0:
        plan = {w: [None if q is None else q * ml_factor / 1000.0 for q in v] for w, v in plan.items()}
    if plan_mode == "annual_mean":              # TRAP: yearly average rates instead of the monthly plan
        for w, v in plan.items():
            for y in range(10):
                vals = [q for q in v[12 * y:12 * y + 12] if q is not None]
                for m in range(12 * y, 12 * y + 12):
                    v[m] = None if v[m] is None else float(np.mean(vals))
    (pw4x, pw4y), ow5, wtab = read_wells(correct=(pw4 == "corrected"))
    # ---- time: 120 months
    sim.tdis.nper = NMON
    sim.tdis.perioddata = [(MONTH, steps_per_month, 1.0)] * NMON
    # ---- wells: add PW-4 to the multi-node well package, same construction as the delivered wells
    maw = gwf.get_package("PWELLS")
    pk0 = maw.packagedata.get_data()
    cn0 = maw.connectiondata.get_data()
    names = [str(r["boundname"]).upper() for r in pk0]
    assert names == ["PW-1", "PW-2", "PW-3"]
    if pw4 == "clamped":                        # TRAP: listed coordinates used, moved to the nearest model row
        pw4y = min(pw4y, mg.extent[3] - 25.0)
    i4, j4 = mg.intersect(pw4x, pw4y)
    assert idomain[0, i4, j4] == 1
    lays = sorted(set(int(c["cellid"][0]) for c in cn0 if c["ifno"] == 0))
    pk = [tuple(r) for r in pk0] + [(3, float(pk0[0]["radius"]), float(pk0[0]["bottom"]), float(pk0[0]["strt"]), "THIEM", len(lays), CL_CREEK_FRESH, "PW-4")]
    cn = [tuple(c) for c in cn0] + [(3, m, (lay, i4, j4), float(cn0[m]["scrn_top"]), float(cn0[m]["scrn_bot"]), -999.0, -999.0) for m, lay in enumerate(lays)]
    per = {}
    for m in range(NMON):
        rec = []
        for n, w in enumerate(("PW-1", "PW-2", "PW-3", "PW-4")):
            q = plan[w][m]
            if q is not None:
                if m == 0 or plan[w][m - 1] is None:
                    rec.append((n, "status", "active"))
                rec.append((n, "rate", -q))
            elif w == "PW-4":                    # not drilled yet
                if m == 0:
                    rec.append((n, "status", "inactive") if pw4_before_2028 == "inactive" else (n, "rate", 0.0))
            elif w == "PW-3":                    # sealed from January 2030
                if plan[w][m - 1] is not None:
                    if pw3_after_2029 == "inactive":
                        rec.append((n, "status", "inactive"))
                    elif pw3_after_2029 == "rate_zero":      # open borehole that does not pump
                        rec.append((n, "rate", 0.0))
                    # "not_mentioned": TRAP, MAW keeps the last rate of December 2029
        per[m] = rec
    gwf.remove_package("PWELLS")
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=4, packagedata=pk, connectiondata=cn, perioddata=per, auxiliary=["CHLORIDE"],
                            boundnames=True, pname="PWELLS", filename="gwf_hp.maw",
                            observations={"maw_obs.csv": [(f"q{n + 1}", "RATE", (n,)) for n in range(4)] +
                                          [(f"f2c{m + 1}", "MAW", (1,), (m,)) for m in range(len(lays))]})
    mwt = gwt.get_package("PWELLS")
    mp0 = mwt.packagedata.get_data()
    gwt.remove_package("PWELLS")
    flopy.mf6.ModflowGwtmwt(gwt, packagedata=[tuple(r) for r in mp0] + [(3, CL_CREEK_FRESH, "PW-4")], boundnames=True, pname="PWELLS",
                            flow_package_name="PWELLS", flow_package_auxiliary_name="CHLORIDE", filename="gwt_hp.mwt",
                            observations={"mwt_obs.csv": [(f"c{n + 1}", "CONCENTRATION", (n,)) for n in range(4)]})
    # ---- Marsh Creek: chloride of the creek water (30 mg/L; 9,500 mg/L west of the weir from January 2027)
    riv = gwf.get_package("CREEK")
    r0 = riv.stress_period_data.get_data(0)
    xc = mg.xcellcenters[0]
    tidal = np.array([xc[r["cellid"][2]] < X_WEIR for r in r0])
    assert tidal.sum() == 15 and len(r0) == 27
    if creek in ("aux_ssm", "aux_no_ssm"):
        base = [(tuple(r["cellid"]), float(r["stage"]), float(r["cond"]), float(r["rbot"]), CL_CREEK_FRESH) for r in r0]
        later = [(b[0], b[1], b[2], b[3], CL_CREEK_TIDAL if t else CL_CREEK_FRESH) for b, t in zip(base, tidal)]
        if creek_blocks == "tidal_only":         # TRAP: the January-2027 block lists only the reaches that change
            later = [b for b, t in zip(later, tidal) if t]
        gwf.remove_package("CREEK")
        # The aux column is named like the species of the delivered Buoyancy package (CHLORIDE): BUY then also gives the
        # creek water the density of its chloride (1012.5 kg/m3 at 9,500 mg/L).  creek_aux="CONCENTRATION" is the TRAP:
        # SSM still works, but BUY treats the creek stage as a head of fresh water.
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data={0: base, M_TIDAL: later}, auxiliary=[creek_aux], pname="CREEK",
                                filename="gwf_hp.riv", maxbound=len(base))
        if creek == "aux_ssm":
            gwt.remove_package("ssm")
            flopy.mf6.ModflowGwtssm(gwt, sources=[("OCEAN", "AUX", "CHLORIDE"), ("INFLOW", "AUX", "CHLORIDE"),
                                                  ("LEAKAGE", "AUX", "CHLORIDE"), ("CREEK", "AUX", creek_aux)])
    elif creek == "cnc":                         # TRAP: tidal creek cells held at 9,500 mg/L from January 2027
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data={M_TIDAL: [(tuple(r["cellid"]), CL_CREEK_TIDAL) for r, t in zip(r0, tidal) if t]})
    elif creek == "as_delivered":
        pass
    # ---- output: observation well OW-5 (deepest layer) and the screened cells of the wells
    io, jo = mg.intersect(*ow5)
    obs = {"cell_obs.csv": [("ow5", "CONCENTRATION", (nlay - 1, io, jo))] +
           [(f"w{c[0] + 1}l{c[2][0] + 1}", "CONCENTRATION", c[2]) for c in cn]}
    flopy.mf6.ModflowUtlobs(gwt, continuous=obs, filename="gwt_hp.obs", digits=10)
    return sim, dict(lays=lays, pw4_cell=(i4, j4), ow5_cell=(io, jo), plan=plan)


def run(ws, keep=False, **opt):
    ws = Path(ws)
    sim, g = build(ws, **opt)
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"MF6 failed in {ws}"
    cw = np.genfromtxt(ws / "mwt_obs.csv", delimiter=",", names=True)
    qw = np.genfromtxt(ws / "maw_obs.csv", delimiter=",", names=True)
    co = np.genfromtxt(ws / "cell_obs.csv", delimiter=",", names=True)
    t = cw["time"] / MONTH                                   # months after 1 January 2025
    c = np.array([cw[f"C{n}"] for n in (1, 2, 3, 4)])
    q = np.array([qw[f"Q{n}"] for n in (1, 2, 3, 4)])
    c = np.where(np.abs(c) > 1e20, np.nan, c)                # inactive wells are written as 1e30
    q = np.where(np.abs(q) > 1e20, 0.0, q)
    c2 = c[1]
    t250 = float("nan")
    for i in range(len(t)):
        if c2[i] > LIMIT:
            t0_, c0_ = (t[i - 1], c2[i - 1]) if i > 0 else (0.0, c2[0])
            t250 = float(t0_ + (LIMIT - c0_) / (c2[i] - c0_) * (t[i] - t0_)) if c0_ < LIMIT else float(t0_)
            break
    pump = np.abs(q[:, -1]) > 1e-9
    blend = float(np.nansum(q[pump, -1] * c[pump, -1]) / q[pump, -1].sum())
    plain = {n: float(np.mean([co[f"W{n}L{lay + 1}"][-1] for lay in g["lays"]])) for n in (1, 2, 3, 4)}
    ans = {"pw2_months_to_250": t250, "pw2_chloride_dec2034_mgL": float(c[1, -1]), "pw1_chloride_dec2034_mgL": float(c[0, -1]),
           "blend_chloride_dec2034_mgL": blend, "ow5_chloride_dec2034_mgL": float(co["OW5"][-1])}
    lst = (ws / "gwf_hp.lst").read_text()
    pdis = [abs(float(v)) for v in re.findall(r"PERCENT DISCREPANCY =\s+([-\d.E+]+)", lst)]
    h = flopy.utils.HeadFile(str(ws / "gwf_hp.hds")).get_data()
    idom = sim.get_model("gwf_hp").dis.idomain.array
    f2 = np.array([qw[f"F2C{m + 1}"] for m in range(len(g["lays"]))])            # flows between PW-2 and its four cells
    c2cells = np.array([co[f"W2L{lay + 1}"] for lay in g["lays"]])
    fw2 = (f2 * c2cells).sum(axis=0) / f2.sum(axis=0)
    diag = {"mf6_seconds": round(time.time() - t0, 1), "flow_max_pct_discrepancy": max(pdis),
            "pw2_mass_balance_max_rel_diff (MWT concentration vs sum(q c)/sum(q) of its connections)": float(np.max(np.abs(fw2 - c2) / c2)),
            "head_min_m": float(h[idom == 1].min()), "head_max_m": float(h[idom == 1].max()),
            "well_chloride_each_december": {f"PW-{n + 1}": [None if np.isnan(v) else round(float(v), 1) for v in c[n, 11::12]] for n in range(4)},
            "rates_dec2034_m3d": [round(float(v), 1) for v in q[:, -1]], "pw4_cell_row_col_1based": [g["pw4_cell"][0] + 1, g["pw4_cell"][1] + 1],
            "plain_mean_screen_cells_dec2034": plain,
            "blend_plain_mean_of_wells_dec2034": float(np.nanmean(c[pump, -1])),
            "blend_rate_weighted_of_cell_means_dec2034": float(sum(q[n, -1] * plain[n + 1] for n in range(4) if pump[n]) / q[pump, -1].sum())}
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return ans, diag


if __name__ == "__main__":
    t0 = time.time()
    ans, diag = run(HERE / "run")
    ans = {k: round(v, 3) for k, v in ans.items()}
    diag["workflow_seconds"] = round(time.time() - t0, 1)
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    (HERE / "run_summary.json").write_text(json.dumps({"answer": ans, "diagnostics": diag}, indent=1))
    print(json.dumps(ans))
    print(json.dumps(diag))
