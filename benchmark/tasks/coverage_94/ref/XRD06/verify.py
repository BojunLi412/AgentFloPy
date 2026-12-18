"""XRD06 verification: uniqueness of the search (monotone response), refinement, mass balances, alternative
formulations, choices left open.  Writes verify.json.     python verify.py [nproc]   (heavy: use a compute node)"""
import json
import re
import shutil
import sys
import tempfile
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import flopy
import common as C
import model

HERE = Path(__file__).resolve().parent
SCHED = ([12.0, 9.0], [5.0, 10.0])


def sched(kw):
    r = model.simulate(*SCHED, with_prt=True, **kw)
    return {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in r.items()}


def fw(args):
    q, kw = args
    return q, float(model.fw2_at_15yr(q, **kw))


def balance():
    """Solute balance of the scheduled run over the 15 years, from the listing budget and the concentration fields."""
    ws = Path(tempfile.mkdtemp(prefix="xrd06bal_", dir=C.tmp_base()))
    wells, op, c0, _ = model.read_inputs()
    periods = [(5 * C.YEAR, 60), (10 * C.YEAR, 120)]
    sim = C.build(ws, periods, c0, [12.0 * 24, 9.0 * 24], wells=wells)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    cend = u.get_data()
    u.close()
    tops = np.array([C.TOP] + C.BOTM[:-1])
    thick = (tops - np.array(C.BOTM))[:, None, None]
    por = np.array(C.PORO)[:, None, None]
    vol = C.DELTA ** 2 * thick * por
    m0, m1 = float((c0 * vol).sum()) * 1e-6, float((cend * vol).sum()) * 1e-6
    lst = (ws / "gwt.lst").read_text()
    blk = lst[lst.rfind("MASS BUDGET FOR ENTIRE MODEL"):]
    inn, out = blk[blk.index("IN:"):blk.index("OUT:")], blk[blk.index("OUT:"):]

    def cum(txt, name):
        m = re.search(r"^\s*%s =\s*([-+0-9.Ee]+)" % name, txt, re.M)
        return float(m.group(1)) * 1e-6
    mb = flopy.utils.CellBudgetFile(str(ws / "gwt.mwt.bud"), precision="double")
    dts = np.concatenate([np.full(p[1], p[0] / p[1]) for p in periods])
    tot = {}
    for name in ("RATE", "RATE-TO-MVR", "FROM-MVR", "GWF"):
        for well in (1, 2, 3):
            v = 0.0
            for (ks, kp), dt in zip(mb.get_kstpkper(), dts):
                rr = mb.get_data(kstpkper=(ks, kp), text=name)[0]
                v += float(rr["q"][rr["node"] == well].sum()) * dt
            tot[f"{name}_well{well}"] = v * 1e-6
    mb.close()
    shutil.rmtree(ws, ignore_errors=True)
    res = {"mass_start_kg": m0, "mass_end_kg": m1, "leachate_in_kg": cum(inn, "RCH"), "boundary_out_kg": cum(out, "CHD"),
           "plant_outfall_kg": -tot["RATE_well1"], "farm_well_kg": -tot["RATE_well3"],
           "ew1_from_aquifer_kg": tot["GWF_well1"], "ew1_to_mover_kg": -tot["RATE-TO-MVR_well1"],
           "iw1_from_mover_kg": tot["FROM-MVR_well2"], "iw1_to_aquifer_kg": -tot["GWF_well2"],
           "expected_leachate_kg": C.RCH * 180.0 * 150.0 * C.LF_CONC * 15 * C.YEAR * 1e-6}
    res["residual_kg"] = (m0 + res["leachate_in_kg"] - res["boundary_out_kg"] - res["plant_outfall_kg"]
                          - res["farm_well_kg"] - m1)
    return res


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    out = {}
    cases = {
        "reference": {},
        "time_steps_24_per_year": dict(steps_per_year=24),
        "grid_7.5m_cells": dict(refine=2),
        "alt_capture_stop_at_weak_sink": dict(prt_stop="weak"),
        "open_recharge_on_top_face_for_tracking": dict(rch_top_face=True),
        "fixed_adv_upstream": dict(scheme="UPSTREAM"),
        "fixed_dsp_xt3d_off": dict(xt3d_off=True),
    }
    with Pool(n) as p:
        res = dict(zip(cases, p.map(sched, cases.values(), chunksize=1)))
        scan = dict(p.map(fw, [(q, {}) for q in range(model.Q_RANGE[0], model.Q_RANGE[1] + 1)], chunksize=1))
        near = {}
        for name in ("time_steps_24_per_year", "grid_7.5m_cells", "fixed_adv_upstream", "fixed_dsp_xt3d_off"):
            near[name] = dict(p.map(fw, [(q, cases[name]) for q in (9, 10, 11, 12, 13)], chunksize=1))
    ref = res["reference"]
    keymap = {"mass_removed_kg": "mass_out_plant_kg", "c_ew1_15yr_ug_L": "c_ew1_end", "fraction_to_fw2": "fraction_to_fw2"}
    for name, r in res.items():
        out[name] = {"keys": {k: r[v] for k, v in keymap.items()},
                     "change": {k: ((r[v] - ref[v]) / ref[v] if k != "fraction_to_fw2" else r[v] - ref[v]) for k, v in keymap.items()},
                     "c_fw2_15yr_scheduled": r["c_fw2_end"], "prt_status": r["_prt_status"], "runtime_s": r["_runtime_s"],
                     "head_min_max": r["_head_min_max"], "c_min": r["_c_min"]}
        print(name, out[name]["keys"], {k: round(v, 4) for k, v in out[name]["change"].items()}, flush=True)
    qs = sorted(scan)
    vals = [scan[q] for q in qs]
    out["search_scan_fw2_at_15yr_by_rate"] = {str(q): scan[q] for q in qs}
    out["search_monotone_decreasing"] = bool(all(b < a for a, b in zip(vals[:-1], vals[1:])))
    out["search_q_min"] = next(q for q in qs if scan[q] <= model.C_LIMIT_FW)
    for name, d in near.items():
        out[name]["fw2_at_15yr_by_rate"] = {str(q): v for q, v in d.items()}
        out[name]["q_min"] = next((q for q in sorted(d) if d[q] <= model.C_LIMIT_FW), None)
    out["mass_balance_scheduled_run"] = balance()
    assert out["search_monotone_decreasing"]
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
    print("scan", {q: round(v, 3) for q, v in scan.items()})
    print("q_min", out["search_q_min"], {k: out[k]["q_min"] for k in near})
    print(out["mass_balance_scheduled_run"])
