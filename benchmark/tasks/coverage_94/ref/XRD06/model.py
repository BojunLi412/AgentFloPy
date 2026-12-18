"""XRD06 reference: pump, treat and re-inject for 1,4-dioxane (MAW + MWT + MVR + MVT, PRT), with a search for
the smallest extraction rate that protects the farm well.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Reads ../../inputs/XRD06/ (wells.csv, operation.csv, dioxane_2026.csv); writes answer.json.
"""
import json
import shutil
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import flopy
import common as C

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parent.parent / "inputs" / "XRD06"
M3H = 24.0                         # m3/d per m3/h
C_LIMIT_FW = 8.0                   # ug/L in the water pumped by FW-2 at the end of year 15
Q_RANGE = (4, 24)                  # whole m3/h searched
STEPS_PER_YEAR = 12


def read_inputs(fix_iw=True):
    w = pd.read_csv(INPUTS / "wells.csv").set_index("name")
    wells = {n: (float(r.x_m), float(r.y_m), float(r.screen_top_m), float(r.screen_bottom_m)) for n, r in w.iterrows()}
    issues = []
    lx = C.NCOL * C.DELTA
    for n, (x, y, st, sb) in list(wells.items()):
        if not (0.0 <= x <= lx):
            # wells.csv puts IW-1 at x = 2025 m, outside the 1,050 m model; the request says IW-1 lies 300 m due
            # west of EW-1 (x = 502.5 - 300 = 202.5 m): the decimal point was lost, 2025.0 for 202.5
            assert n == "IW-1" and abs(x / 10.0 - (wells["EW-1"][0] - 300.0)) < 1e-9
            issues.append(f"{n}: x = {x} m in wells.csv is outside the model (0-{lx:.0f} m); used "
                          f"{wells['EW-1'][0] - 300.0} m (300 m west of EW-1, as the request states)")
            if fix_iw:
                wells[n] = (wells["EW-1"][0] - 300.0, y, st, sb)
            else:                                     # trap: clipped to the last column
                wells[n] = (lx - C.DELTA / 2, y, st, sb)
    op = pd.read_csv(INPUTS / "operation.csv")
    df = pd.read_csv(INPUTS / "dioxane_2026.csv")
    c0 = np.zeros((C.NLAY, C.NROW, C.NCOL))
    i = ((C.NROW * C.DELTA - df["y_m"].to_numpy()) // C.DELTA).astype(int)
    j = (df["x_m"].to_numpy() // C.DELTA).astype(int)
    c0[df["layer"].to_numpy() - 1, i, j] = df["dioxane_ug_L"].to_numpy()
    return wells, op, c0, issues


def release_points():
    rp = pd.read_csv(INPUTS / "release_points.csv")
    assert len(rp) == 40
    return [(float(r.x_m), float(r.y_m), float(r.z_m)) for r in rp.itertuples()]


def simulate(q_m3h, years, with_prt=False, prt_period=1, keep=False, ws=None, steps_per_year=STEPS_PER_YEAR,
             fix_iw=True, m3h=M3H, **bkw):
    """q_m3h: list of EW-1 rates (m3/h), years: list of period lengths (years)."""
    ws = Path(ws or tempfile.mkdtemp(prefix="xrd06_", dir=C.tmp_base()))
    wells, op, c0, issues = read_inputs(fix_iw)
    periods = [(y * C.YEAR, int(round(y * steps_per_year))) for y in years]
    refine = bkw.get("refine", 1)
    sim = C.build(ws, periods, c0, [q * m3h for q in q_m3h], wells=wells,
                  prt_release=release_points() if with_prt else None, prt_period=prt_period, **bkw)
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    rt = time.time() - t0
    assert ok, (ws / "mfsim.lst").read_text()[-1500:]
    res = {"_runtime_s": rt, "_issues": issues}
    nper = len(periods)
    dts = np.concatenate([np.full(p[1], p[0] / p[1]) for p in periods])
    qstep = np.concatenate([np.full(p[1], q * m3h) for p, q in zip(periods, q_m3h)])
    if bkw.get("mwt", True):
        mu = flopy.utils.HeadFile(str(ws / "gwt.mwt.ucn"), text="CONCENTRATION")
        cw = mu.get_data(totim=mu.get_times()[-1]).ravel()
        mu.close()
        res["c_ew1_end"], res["c_iw1_end"], res["c_fw2_end"] = float(cw[0]), float(cw[1]), float(cw[2])
        mb = flopy.utils.CellBudgetFile(str(ws / "gwt.mwt.bud"), precision="double")
        tot = {}
        for name in ("RATE", "RATE-TO-MVR", "GWF", "FROM-MVR"):
            if name.encode().rjust(16) not in mb.get_unique_record_names():
                continue
            v = 0.0
            for (ks, kp), dt in zip(mb.get_kstpkper(), dts):
                rr = mb.get_data(kstpkper=(ks, kp), text=name)[0]
                key = "node" if name != "GWF" else "node"
                v += float(rr["q"][rr[key] == 1].sum()) * dt             # well 1 = EW-1
            tot[name] = v
        mb.close()
        res["mass_out_plant_kg"] = -tot.get("RATE", 0.0) * 1e-6           # the 30 % that leave for good
        res["_mass_to_mover_kg"] = -tot.get("RATE-TO-MVR", 0.0) * 1e-6
        res["_mass_aquifer_to_well_kg"] = tot.get("GWF", 0.0) * 1e-6
    else:
        cb = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
        m = cb.get_data(text="MAW")[-1]
        cb.close()
        u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
        c = u.get_data()
        u.close()
        for nm, tag in (("EW-1", "c_ew1_end"), ("FW-2", "c_fw2_end")):
            cells = [cc for cc, _, _ in C.well_cells(nm, wells, refine, bkw.get("ew_layers") if nm == "EW-1" else None)]
            nodes = [cc[0] * C.NROW * refine * C.NCOL * refine + cc[1] * C.NCOL * refine + cc[2] + 1 for cc in cells]
            qs = np.array([float(m["q"][m["node"] == n].sum()) for n in nodes])
            res[tag] = float(sum(q * c[cc] for q, cc in zip(qs, cells)) / qs.sum())
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    cend = u.get_data()
    u.close()
    res["_c_cells_ew1"] = [float(cend[cc]) for cc, _, _ in C.well_cells("EW-1", wells, refine, bkw.get("ew_layers"))]
    res["_c_cells_fw2"] = [float(cend[cc]) for cc, _, _ in C.well_cells("FW-2", wells, refine)]
    res["_c_min"] = float(cend.min())
    cb = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
    res["_maw_flows_end"] = [round(float(v), 2) for v in cb.get_data(text="MAW")[-1]["q"]]
    cb.close()
    hf = flopy.utils.HeadFile(str(ws / "gwf.hds"))
    h = hf.get_data()
    hf.close()
    res["_head_min_max"] = [float(h.min()), float(h.max())]
    if with_prt:
        trk = pd.read_csv(ws / "prt.trk.csv")
        end = trk.sort_values(["irpt", "t"]).groupby("irpt").tail(1)
        nn = C.NROW * refine * C.NCOL * refine

        def nodes(nm):
            out = []
            for cc, _, _ in C.well_cells(nm, wells, refine, bkw.get("ew_layers") if nm == "EW-1" else None):
                if bkw.get("zone_footprint"):
                    i0, j0 = (cc[1] // refine) * refine, (cc[2] // refine) * refine
                    out += [cc[0] * nn + i * C.NCOL * refine + j + 1 for i in range(i0, i0 + refine)
                            for j in range(j0, j0 + refine)]
                else:
                    out.append(cc[0] * nn + cc[1] * C.NCOL * refine + cc[2] + 1)
            return out
        done = ~end["istatus"].isin([1, 10])
        res["fraction_to_fw2"] = float((end["icell"].isin(nodes("FW-2")) & done).sum() / len(end))
        res["_fraction_to_ew1"] = float((end["icell"].isin(nodes("EW-1")) & done).sum() / len(end))
        res["_prt_status"] = {int(k): int(v) for k, v in zip(*np.unique(end["istatus"], return_counts=True))}
        res["_prt_max_travel_yr"] = float((end["t"] - end["trelease"]).max() / C.YEAR)
        res["_prt_n"] = int(len(end))
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return res


def fw2_at_15yr(q, **kw):
    return simulate([q], [15.0], save_budget=False, **kw)["c_fw2_end"]


def search_qmin(**kw):
    lo, hi = Q_RANGE
    n = 2
    c_lo, c_hi = fw2_at_15yr(lo, **kw), fw2_at_15yr(hi, **kw)
    if c_hi > C_LIMIT_FW:
        return None, n
    if c_lo <= C_LIMIT_FW:
        return lo, n
    while hi - lo > 1:
        mid = (lo + hi) // 2
        n += 1
        if fw2_at_15yr(mid, **kw) <= C_LIMIT_FW:
            hi = mid
        else:
            lo = mid
    return hi, n


def answers(**kw):
    wells, op, c0, issues = read_inputs(kw.get("fix_iw", True))
    q = [float(v) for v in op["ew1_rate_m3_per_h"]]
    yrs = [float(b - a) for a, b in zip(op["start_year"], op["end_year"])]
    r = simulate(q, yrs, with_prt=True, prt_period=1, **kw)
    qmin, n = search_qmin(**kw)
    out = {"mass_removed_kg": r.get("mass_out_plant_kg"), "c_ew1_15yr_ug_L": r["c_ew1_end"],
           "fraction_to_fw2": r["fraction_to_fw2"], "q_min_m3_per_h": qmin}
    out.update({k: v for k, v in r.items() if k.startswith("_")})
    out["_c_fw2_15yr_scheduled"] = r["c_fw2_end"]
    out["_n_runs"] = n + 1
    return out


KEYS = ["mass_removed_kg", "c_ew1_15yr_ug_L", "fraction_to_fw2", "q_min_m3_per_h"]

if __name__ == "__main__":
    import sys
    t0 = time.time()
    if len(sys.argv) > 1 and sys.argv[1] == "scan":
        for q in range(Q_RANGE[0], Q_RANGE[1] + 1, 2):
            print(q, round(fw2_at_15yr(q), 4), flush=True)
    else:
        a = answers()
        (HERE / "answer.json").write_text(json.dumps({k: (round(float(a[k]), 4) if a[k] is not None else None) for k in KEYS}, indent=1))
        print(json.dumps(a, indent=1, default=float))
    print("wall time", round(time.time() - t0, 1), "s")
