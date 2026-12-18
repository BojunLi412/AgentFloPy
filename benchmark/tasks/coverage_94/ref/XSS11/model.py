"""XSS11 reference: Larkspur Regulating Reservoir, 2027 season with the north-bench liner and the new schedule.

Loads the delivered model (tasks/coverage_94/inputs/XSS11/model), edits it exactly as the request says, runs MF6 and extracts
the five graded numbers.

    solve(variant=None, ws=None) -> dict of answers        (variant: switches for trap / verification runs)
    python model.py                                        -> writes answer.json, prints the wall time

What the reference does to the delivered model
 1. TDIS: the eight periods of the 2027 schedule (start 2027-03-01), one-day time steps.
 2. LAK period data: diversion (INFLOW) and release (WITHDRAWAL) of the schedule, acre-ft/d * 43560 = ft3/d; the
    rainfall and evaporation time series of the delivered model are kept.
 3. LAK starting stage from the stated starting storage and the stage-volume relation that the lake's own
    connections define (sum of cell area * depth over the top of each connected cell).
 4. LAK LENGTH_CONVERSION 3.28081 and TIME_CONVERSION 86400 (the overflow weir is computed with g in m/s2 otherwise).
 5. TVK from 1 July (period 5): K = 0.003 ft/d and K33 = 1.0 (a ratio, because the NPF package uses K33OVERK) for
    the layer-1 cells below the lined floor.
 6. LAK computes the lake-to-cell conductance (A * K33 / half cell thickness) once at the start and does not see
    the TVK change.  The reference therefore runs MF6 through the API (libmf6) and sets SATCOND of the lined
    connections to the value that follows from the new K33 before the first time step of July.
    Equivalent alternatives (verify.py): stop and restart the simulation at the liner date ("restart"), or give
    TVK the K33 that makes the total reservoir-to-sand resistance right without touching LAK ("comp").
 7. IMS: tight closure (the delivered values are loose).
"""
from __future__ import annotations
import csv, json, re, shutil, sys, time
from datetime import date
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import INPUTS, REF, BIN, scratch, run_mf6  # noqa: E402

TID = "XSS11"
NAME = "lark"
SRC = INPUTS / TID
ACFT = 43560.0                      # ft3 per acre-ft
GPM = 7.4805 / 1440.0               # gpm per ft3/d (1 ft3 = 7.4805 US gallons, as the request states)
START = date(2027, 3, 1)
T_END = 245.0                       # end of 31 October 2027
# what the request states
V0_ACFT = 60.0                      # storage at 00:00 on 1 March 2027
LINER = (2400.0, 3500.0, 2500.0, 3000.0)   # x0, x1, y0, y1 of the lined part of the floor
LINER_AREA = 550000.0               # ft2 (stated: 1100 ft by 500 ft)
K_LINER = 0.003                     # ft/d, isotropic
LINER_THK = 2.0                     # ft = thickness of layer 1 below the floor
T_LINER = 122.0                     # 00:00 on 1 July 2027
PZ = (2925.0, 3075.0, 1)            # x, y, layer (0-based: layer 2) of piezometer PZ-N2
T_STAGE1, T_STAGE2, T_SEEP0, T_SEEP1, T_PZ = 76.0, 214.0, 122.0, 214.0, 184.0
TIGHT = dict(outer_dvclose=1e-5, outer_maximum=200, inner_maximum=300, inner_dvclose=1e-6,
             rcloserecord=[0.01, "strict"], linear_acceleration="BICGSTAB")
KEYS = ["stage_15may_ft", "stage_30sep_ft", "seepage_jul_sep_acft", "toe_drain_peak_gpm", "head_pzn2_31aug_ft"]
TOL = {"stage_15may_ft": ["abs", 0.10], "stage_30sep_ft": ["abs", 0.10], "seepage_jul_sep_acft": ["rel", 0.05],
       "toe_drain_peak_gpm": ["rel", 0.04], "head_pzn2_31aug_ft": ["abs", 0.05]}


# ------------------------------------------------------------------ helpers that only read the solver's inputs
def read_schedule():
    rows = []
    with open(SRC / "operation_schedule_2027.csv") as f:
        for r in csv.DictReader(f):
            y, m, d = map(int, r["from_date"].split("-"))
            rows.append(((date(y, m, d) - START).days, float(r["diversion_acft_per_day"]), float(r["release_acft_per_day"])))
    assert rows[0][0] == 0 and all(b[0] > a[0] for a, b in zip(rows, rows[1:]))
    return rows


def cell_geometry(gwf):
    """Centre and area of every cell2d from the DISV vertices (shoelace)."""
    disv = gwf.disv
    verts = {int(v[0]): (float(v[1]), float(v[2])) for v in disv.vertices.array}
    c2 = disv.cell2d.array
    n = len(c2)
    xc, yc, area = np.zeros(n), np.zeros(n), np.zeros(n)
    for r in c2:
        i = int(r[0]); nv = int(r[3])
        p = np.array([verts[int(j)] for j in list(r)[4:4 + nv]])
        x, y = p[:, 0], p[:, 1]
        area[i] = 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
        xc[i], yc[i] = float(r[1]), float(r[2])
    return xc, yc, area


def lake_cells(gwf):
    """cell2d index (0-based) of every lake connection, in the order of the connection data."""
    cd = gwf.get_package("reservoir").connectiondata.array
    assert all(str(c).upper() == "VERTICAL" for c in cd["claktype"])
    cid = np.array([c[1] for c in cd["cellid"]]); lay = np.array([c[0] for c in cd["cellid"]])
    assert (lay == 0).all()
    return cid


def stage_from_volume(area, tops, vol):
    """Invert V(stage) = sum(area * max(stage - top, 0)) (the LAK rule for vertical connections)."""
    lev = np.unique(tops)
    for z in lev[::-1]:
        v = float(np.sum(area * np.clip(z - tops, 0.0, None)))
        if vol >= v:
            return float(z + (vol - v) / area[tops <= z].sum())
    raise ValueError("volume below the lowest floor")


def shift_time_files(ws, dt):
    """Restart helper: move the time axis of the TS and TAS files by -dt."""
    p = Path(ws) / f"{NAME}.rcha.tas"
    p.write_text(re.sub(r"(?im)^(BEGIN time)\s+([-\d.Ee+]+)", lambda m: f"{m.group(1)} {float(m.group(2)) - dt:.8f}", p.read_text()))
    p = Path(ws) / f"{NAME}.lak.ts"
    out, inblock = [], False
    for line in p.read_text().splitlines():
        if line.strip().lower().startswith("begin timeseries"):
            inblock = True; out.append(line); continue
        if line.strip().lower().startswith("end timeseries"):
            inblock = False
        if inblock and line.strip():
            f = line.split(); f[0] = f"{float(f[0]) - dt:.8f}"; line = "  " + "  ".join(f)
        out.append(line)
    p.write_text("\n".join(out) + "\n")


# ------------------------------------------------------------------ the model
def solve(variant: dict | None = None, ws=None) -> dict:
    v = dict(liner="api", start="geometry", ims="tight", cells="ok", weir=True, drain="all", dt=1.0, periods="schedule",
             k_liner=K_LINER, keep=False, info=False)
    v.update(variant or {})
    ws = Path(ws) if ws is not None else scratch(TID, "ref")
    if v["liner"] == "restart":
        return _solve_restart(v, ws)
    sim, gwf, meta = _edit(v, ws, t0=0.0, t1=T_END)
    sim.write_simulation(silent=True)
    strict = v["ims"] == "tight" and not v.get("sim_continue") and not v.get("allow_fail")
    if v["liner"] == "api":
        _run_api(ws, meta, strict)
    else:
        run_mf6(ws, must_converge=strict)
    ans = _extract(ws, v, meta)
    if v.get("allow_fail"):            # trap runs only: number of time steps that MF6 reports as not converged
        ans["_nonconverged_steps"] = len(re.findall(r"Solution\s+1 did not converge", (ws / "mfsim.lst").read_text()))
    if not v["keep"]:
        _clean(ws)
    return ans


def _edit(v, ws, t0, t1, strt=None, stage0=None, liner_in_npf=False):
    """Load the delivered model and apply the request for the time window t0..t1 (days from 1 March 2027)."""
    src_model = Path(v["model_dir"]) if v.get("model_dir") else SRC / "model"     # model_dir: verification only
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(src_model), verbosity_level=0)
    sim.set_sim_path(str(ws))
    gwf = sim.get_model(NAME)
    lak = gwf.get_package("reservoir")
    xc, yc, area = cell_geometry(gwf)
    top = np.asarray(gwf.disv.top.array); botm = np.asarray(gwf.disv.botm.array)
    lc = lake_cells(gwf)
    # --- 0. what the request says about the delivered model (asserted, not used)
    assert gwf.disv.nlay.get_data() == 3 and abs(sim.tdis.perioddata.array["perlen"].sum() - 245.0) < 1e-9
    ol = lak.outlets.array
    assert len(ol) == 1 and str(ol["couttype"][0]).upper() == "WEIR" and ol["invert"][0] == 5230.0 and ol["width"][0] == 12.0
    assert sorted(set(top[lc])) == [5202.0, 5204.0, 5206.0]                      # three benches
    assert top[lc][np.argmax(yc[lc])] == 5206.0 and top[lc][np.argmax(xc[lc] - yc[lc])] == 5202.0   # north / south-east
    dr = gwf.get_package("toe_drain").stress_period_data.get_data(0)
    reach = np.array([str(b).lower() for b in dr["boundname"]])
    assert set(reach) == {"toe_north", "toe_east", "toe_south"} and all(c[0] == 1 for c in dr["cellid"])   # in the sand
    mv = gwf.mvr.perioddata.get_data(0)
    assert sorted(int(i) for i in mv["id1"]) == sorted(np.where(reach != "toe_south")[0].tolist())   # pump-back: north, east
    assert all(str(a).lower() == "reservoir" for a in mv["pname2"]) and np.allclose(mv["value"], 1.0)
    ipz0 = int(np.argmin(np.hypot(xc - PZ[0], yc - PZ[1])))
    assert v.get("model_dir") or (botm[0][ipz0] >= 5190.0 and botm[1][ipz0] <= 5180.0)     # the screen is in layer 2
    # --- 1. time: schedule periods (cut at the liner date and at t0, t1), one-day steps
    sched = read_schedule()
    cuts = sorted({float(r[0]) for r in sched} | {T_LINER, T_END})
    if v["periods"] == "daily":
        cuts = [float(i) for i in range(int(T_END) + 1)]
    cuts = [c for c in cuts if t0 - 1e-9 <= c <= t1 + 1e-9]
    assert cuts[0] == t0 and cuts[-1] == t1
    plen = np.diff(cuts)
    nstp = [int(round(L / v["dt"])) for L in plen]
    assert sum(plen) == t1 - t0 and all(abs(n * v["dt"] - L) < 1e-9 for n, L in zip(nstp, plen))
    sim.tdis.nper = len(plen)
    sim.tdis.perioddata = [(float(L), n, 1.0) for L, n in zip(plen, nstp)]
    sim.tdis.start_date_time = "2027-03-01"
    # --- 2. reservoir operation
    def rates(t):
        row = [r for r in sched if r[0] <= t + 1e-9][-1]
        return row[1] * ACFT, row[2] * ACFT
    old0 = [tuple(r) for r in lak.perioddata.get_data(0) if str(r[1]).upper() not in ("INFLOW", "WITHDRAWAL")]
    assert sorted(str(r[1]).upper() for r in old0) == ["EVAPORATION", "RAINFALL"]
    per = {}
    for ip, tstart in enumerate(cuts[:-1]):
        q, w = rates(tstart)
        per[ip] = ([(0, str(r[1]).upper(), r[2]) for r in old0] if ip == 0 else []) + [(0, "INFLOW", q), (0, "WITHDRAWAL", w)]
    for k in list(lak.perioddata.get_data().keys()):
        if k not in per:
            lak.perioddata.remove_transient_key(k)
    lak.perioddata.set_data(per)
    # --- 3. starting stage from the starting storage and the lake's own geometry
    a_l, top_l = area[lc], top[lc]
    assert abs(a_l.sum() - 1.4e6) < 1.0                       # stated: floor 1400 ft by 1000 ft
    if stage0 is None:
        if v["start"] == "geometry":
            stage0 = stage_from_volume(a_l, top_l, V0_ACFT * ACFT)
        elif v["start"] == "flat":                             # trap: flat floor at the lowest elevation
            stage0 = float(top_l.min() + V0_ACFT * ACFT / a_l.sum())
        elif v["start"] == "mean":                             # variant: flat floor at the mean elevation
            stage0 = float(np.sum(a_l * top_l) / a_l.sum() + V0_ACFT * ACFT / a_l.sum())
        elif v["start"] == "delivered":
            stage0 = float(lak.packagedata.array["strt"][0])
        else:
            stage0 = float(v["start"])
    pk = lak.packagedata.array
    lak.packagedata.set_data([(0, stage0, int(pk["nlakeconn"][0]), str(pk["boundname"][0]))])
    # --- 4. unit conversions of the weir equation (model in feet and days)
    if v["weir"]:
        lak.length_conversion = v.get("weir_len", 3.28081)
        lak.time_conversion = 86400.0
    # --- 5. liner
    lined = lc[(xc[lc] > LINER[0]) & (xc[lc] < LINER[1]) & (yc[lc] > LINER[2]) & (yc[lc] < LINER[3])]
    assert abs(area[lined].sum() - LINER_AREA) < 1.0, area[lined].sum()
    assert np.allclose(top[lined] - botm[0][lined], LINER_THK)
    k_old = np.asarray(gwf.npf.k.array)[0]
    r_old = np.asarray(gwf.npf.k33.array)[0]
    assert gwf.npf.k33overk.get_data()
    k33_old = k_old * r_old
    kl = v["k_liner"]
    mode = v["liner"]
    cells = [(0, int(i)) for i in lined]
    if v["cells"] == "shift":      # trap: the 1-based numbers of the text files used as 0-based flopy indices
        cells = [(1, int(i) + 1) for i in lined]
    iper_liner = cuts.index(T_LINER) if T_LINER in cuts[:-1] else None
    tv = []
    if mode in ("api", "tvk", "comp", "k_only", "k33_abs") and iper_liner is not None and not liner_in_npf:
        for c, i in zip(cells, lined):
            tv.append((c, "K", kl))
            if mode in ("api", "tvk"):
                tv.append((c, "K33", 1.0))                     # ratio K33/K (K33OVERK): isotropic liner
            elif mode == "k33_abs":
                tv.append((c, "K33", kl))                      # wrong: read as a ratio -> K33 = kl * kl
            elif mode == "comp":                               # total vertical resistance of the 2-ft layer = thk / kl
                k33c = 1.0 / (2.0 / kl - 1.0 / k33_old[i])
                tv.append((c, "K33", k33c / kl))
        if iper_liner == 0:
            raise ValueError("liner at the start: use liner_in_npf")
        gwf.npf.tvk.initialize(filename=f"{NAME}.npf.tvk", perioddata={iper_liner: tv})
    if liner_in_npf or mode == "from_start":
        k = np.asarray(gwf.npf.k.array).copy(); r = np.asarray(gwf.npf.k33.array).copy()
        k[0][lined] = kl; r[0][lined] = 1.0
        gwf.npf.k = k; gwf.npf.k33 = r
    # --- 6. solver
    if v["ims"] != "delivered":
        kw = dict(TIGHT)
        if isinstance(v["ims"], dict):
            kw = dict(v["ims"]) if v["ims"].get("replace") else {**kw, **v["ims"]}
            kw.pop("replace", None)
        sim.remove_package("ims")
        ims = flopy.mf6.ModflowIms(sim, print_option="SUMMARY", **kw)
        sim.register_ims_package(ims, [NAME])
    if v.get("sim_continue"):
        sim.name_file.continue_ = True
    if v.get("lak_stage_close"):
        lak.maximum_stage_change = v["lak_stage_close"]
    if strt is not None:
        gwf.ic.strt = strt
    gwf.oc.saverecord.set_data({0: [("HEAD", "ALL"), ("BUDGET", "ALL")]})
    gwf.oc.printrecord.set_data({0: [("BUDGET", "LAST")]})
    # the lake-to-cell conductance that belongs to the lined floor (bed leakance not used: DNODATA)
    assert all(float(b) > 1e29 for b in lak.connectiondata.array["bedleak"])
    conn_of = {int(c): j for j, c in enumerate(lc)}
    meta = dict(stage0=stage0, lined=lined, lined_conn=np.array([conn_of[int(i)] for i in lined]),
                satcond_new=area[lined] * kl / (0.5 * LINER_THK), satcond_old=area[lined] * k33_old[lined] / (0.5 * LINER_THK),
                xc=xc, yc=yc, area=area, lc=lc, t0=t0, n_lined=len(lined))
    return sim, gwf, meta


def _run_api(ws, meta, strict=True):
    """Run MF6 through the API and give the lined lake connections their new conductance from the liner date on."""
    from modflowapi import ModflowApi
    mf6 = ModflowApi(str(BIN / "libmf6.so"), working_directory=str(ws))
    mf6.initialize()
    addr = mf6.get_var_address("SATCOND", NAME.upper(), "RESERVOIR")
    done = False
    t, tend = mf6.get_current_time(), mf6.get_end_time()
    while t < tend - 1e-9:
        if not done and t >= T_LINER - meta["t0"] - 1e-9:
            sc = mf6.get_value_ptr(addr)
            assert np.allclose(sc[meta["lined_conn"]], meta["satcond_old"], rtol=1e-6), "unexpected lake conductance"
            sc[meta["lined_conn"]] = meta["satcond_new"]
            done = True
        mf6.update()
        t = mf6.get_current_time()
    mf6.finalize()
    assert done
    txt = (Path(ws) / "mfsim.lst").read_text()
    if "Normal termination" not in txt or (strict and "did not converge" in txt.lower()):
        raise RuntimeError(f"API run in {ws} did not end cleanly")


def _series(ws):
    ws = Path(ws)
    stg = flopy.utils.HeadFile(str(ws / f"{NAME}.lak.stg"), text="STAGE")
    t = np.array(stg.get_times())
    stage = stg.get_alldata().reshape(len(t), -1)[:, 0]
    lb = flopy.utils.CellBudgetFile(str(ws / f"{NAME}.lak.cbc"))
    seep = np.array([r["q"].sum() for r in lb.get_data(text="GWF")])           # + into the lake
    lakbud = {n.decode().strip(): np.array([r["q"].sum() for r in lb.get_data(text=n)])
              for n in lb.get_unique_record_names() if n.decode().strip() not in ("AUXILIARY", "FLOW-JA-FACE")}
    cb = flopy.utils.CellBudgetFile(str(ws / f"{NAME}.cbc"))
    drn = np.array([r["q"].sum() for r in cb.get_data(text="DRN")])             # not moved (gravity outfall)
    mvr = np.array([r["q"].sum() for r in cb.get_data(text="DRN-TO-MVR")])      # pumped back
    hf = flopy.utils.HeadFile(str(ws / f"{NAME}.hds"))
    return dict(t=t, stage=stage, seep=seep, drn=drn, mvr=mvr, hf=hf, lakbud=lakbud, lb=lb)


def _extract(ws, v, meta, parts=None):
    """parts: list of (ws, time offset) for a restarted run; otherwise the single folder ws."""
    parts = parts or [(ws, 0.0)]
    T, S, Q, D, M, H = [], [], [], [], [], {}
    for w, off in parts:
        s = _series(w)
        T.append(s["t"] + off); S.append(s["stage"]); Q.append(s["seep"]); D.append(s["drn"]); M.append(s["mvr"])
        for tt in s["t"]:
            if abs(tt + off - T_PZ) < 1e-6:
                H[T_PZ] = s["hf"].get_data(totim=tt)[:, 0, :]
        last = s
    t, stage, seep, drn, mvr = map(np.concatenate, (T, S, Q, D, M))
    dt = np.diff(np.concatenate([[0.0], t]))
    at = lambda x: int(np.argmin(np.abs(t - x)))
    assert all(abs(t[at(x)] - x) < 1e-6 for x in (T_STAGE1, T_STAGE2, T_SEEP0, T_SEEP1, T_PZ))
    xc, yc = meta["xc"], meta["yc"]
    dpz = np.hypot(xc - PZ[0], yc - PZ[1])
    ipz = int(np.argmin(dpz))
    if v.get("model_dir"):                                            # refined grid of verify.py: the point is a
        near = np.where(dpz < dpz.min() + 1e-6)[0]                    # cell corner there -> mean of the 4 cells
    else:
        assert dpz[ipz] < 1e-6                                        # the piezometer is at a cell centre
        near = np.array([ipz])
    win = (t > T_SEEP0 + 1e-6) & (t <= T_SEEP1 + 1e-6)
    drain = (drn + mvr) if v["drain"] == "all" else drn if v["drain"] == "drn_only" else mvr
    head = H[T_PZ]
    ipz_use, lay = (ipz + 1, PZ[2] + 1) if v["cells"] == "shift" else (ipz, PZ[2])
    ans = {
        "stage_15may_ft": float(stage[at(T_STAGE1)]),
        "stage_30sep_ft": float(stage[at(T_STAGE2)]),
        "seepage_jul_sep_acft": float(-(seep[win] * dt[win]).sum() / ACFT),
        "toe_drain_peak_gpm": float((-drain * GPM).max()),          # largest daily mean flow of the season
        "head_pzn2_31aug_ft": float(head[lay, ipz_use]) if len(near) == 1 else float(head[lay, near].mean()),
    }
    if v["info"]:
        ans["_info"] = dict(t=t, stage=stage, seep=seep, drn=drn, mvr=mvr, stage0=meta["stage0"], n_lined=meta["n_lined"],
                            t_peak=float(t[int(np.argmax(-drain))]),
                            lakbud=last["lakbud"], head=head)
    return ans


def _solve_restart(v, ws):
    """Alternative to the API: run to the liner date, then restart with the lined K in the NPF package."""
    wa, wb = ws / "a", ws / "b"
    for w in (wa, wb):
        if w.exists():
            shutil.rmtree(w)
        w.mkdir(parents=True)
    va = dict(v, liner="none")
    sim, gwf, meta = _edit(va, wa, 0.0, T_LINER)
    sim.write_simulation(silent=True); run_mf6(wa)
    sa = _series(wa)
    h_end = sa["hf"].get_data(totim=sa["t"][-1])[:, 0, :]
    sim, gwf, metab = _edit(va, wb, T_LINER, T_END, strt=h_end, stage0=float(sa["stage"][-1]), liner_in_npf=True)
    sim.write_simulation(silent=True)
    shift_time_files(wb, T_LINER)
    run_mf6(wb)
    ans = _extract(ws, v, meta, parts=[(wa, 0.0), (wb, T_LINER)])
    if not v["keep"]:
        _clean(ws)
    return ans


def _clean(ws):
    from common import clean_binaries
    clean_binaries(ws)


if __name__ == "__main__":
    t0 = time.time()
    a = solve()
    dt = time.time() - t0
    (REF / TID / "answer.json").write_text(json.dumps(a, indent=1))
    print(json.dumps(a, indent=1)); print(f"wall time {dt:.1f} s")
