"""XRD04 reference: pump-and-treat in dual-porosity sandstone, shutdown and rebound (GWF + GWT with IST).

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Reads ../../inputs/XRD04/ (k_bulk_mps.asc, tce_2025.csv, pumping.csv); writes answer.json.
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
INPUTS = HERE.parent.parent / "inputs" / "XRD04"

EW = (385.0, 395.0)            # extraction borehole EW-1 (x, y) -> row 21, column 39
BH = EW                        # the target applies to the fracture water at EW-1 itself
T_TOTAL_YR = 42.0              # 12 years of pumping + 30 years after shutdown
STEPS_PER_YEAR = 12
C_TARGET = 750.0               # ug/L
LPM = 1.44                     # 1 L/min = 1.44 m3/d


def rc(x, y):
    return int((C.NROW * C.DELTA - y) // C.DELTA), int(x // C.DELTA)


def read_inputs(flip=True):
    lines = (INPUTS / "k_bulk_mps.asc").read_text().split("\n")
    hdr = {l.split()[0].lower(): float(l.split()[1]) for l in lines[:6]}
    assert int(hdr["ncols"]) == C.NCOL and int(hdr["nrows"]) == C.NROW and hdr["cellsize"] == C.DELTA
    k = np.array([[float(v) for v in l.split()] for l in lines[6:6 + C.NROW]])       # first row = north
    df = pd.read_csv(INPUTS / "tce_2025.csv")
    assert len(df) == C.NROW * C.NCOL
    if flip:                                                       # place every value by its coordinates
        c0 = np.zeros((C.NROW, C.NCOL))
        i = ((C.NROW * C.DELTA - df["y_m"].to_numpy()) // C.DELTA).astype(int)
        j = (df["x_m"].to_numpy() // C.DELTA).astype(int)
        c0[i, j] = df["tce_ug_L"].to_numpy()
    else:                                                          # trap: file order taken as row order
        c0 = df["tce_ug_L"].to_numpy().reshape(C.NROW, C.NCOL)
    pump = pd.read_csv(INPUTS / "pumping.csv")
    return k, c0, pump


def run(refine=1, steps_per_year=STEPS_PER_YEAR, flip=True, keep=False, ws=None, lpm=LPM, shutoff=True, **bkw):
    ws = Path(ws or tempfile.mkdtemp(prefix="xrd04_", dir=C.tmp_base()))
    k, c0, pump = read_inputs(flip)
    periods, wells = [], {}
    iw = rc(*EW)
    assert (iw[0] + 1, iw[1] + 1) == (21, 39)
    for n, p in enumerate(pump.itertuples()):
        yrs = p.end_year - p.start_year
        periods.append((yrs * C.YEAR, int(round(yrs * steps_per_year))))
        wells[n] = [(iw, -p.rate_L_per_min * lpm)]
    t_pump_yr = float(pump["end_year"].max())
    rest = T_TOTAL_YR - t_pump_yr
    periods.append((rest * C.YEAR, int(round(rest * steps_per_year))))
    if shutoff:
        wells[len(periods) - 1] = []              # empty block: the well is off after shutdown
    sim = C.build(ws, k, periods, c0, wells=wells, refine=refine, **bkw)
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    rt = time.time() - t0
    assert ok, (ws / "mfsim.lst").read_text()[-1500:]
    r = refine
    nrow, ncol, delta = C.NROW * r, C.NCOL * r, C.DELTA / r
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    times = np.array(u.get_times())
    ib, jb = rc(*BH)
    sl = (slice(ib * r, ib * r + r), slice(jb * r, jb * r + r))
    cbh = np.array([u.get_data(totim=t)[0][sl].mean() for t in times])
    cmin = float(min(u.get_data(totim=t).min() for t in times[::24]))
    ty = times / C.YEAR
    i_off = int(np.argmin(np.abs(ty - t_pump_yr)))
    assert abs(ty[i_off] - t_pump_yr) < 1e-6
    # mass removed by the well: sum over all pumping time steps of the SSM sink at the well cells
    cbc = flopy.utils.CellBudgetFile(str(ws / "gwt.cbc"), precision="double")
    kk, tt = cbc.get_kstpkper(), np.array(cbc.get_times())
    dts = np.diff(np.concatenate([[0.0], tt]))
    wnodes = [(iw[0] * r + a) * ncol + iw[1] * r + b + 1 for a in range(r) for b in range(r)]
    removed = 0.0
    for (ks, kp), dt in zip(kk, dts):
        if kp >= len(pump):
            break
        rec = cbc.get_data(kstpkper=(ks, kp), text="SOURCE-SINK MIX")[0]
        removed += -rec["q"][np.isin(rec["node"], wnodes)].sum() * dt
    cbc.close()
    # time after which BH-C stays below the target for the rest of the simulation
    above = np.where(cbh >= C_TARGET)[0]
    if cbh[-1] >= C_TARGET:
        t_comp = None
    elif len(above) == 0:
        t_comp = 0.0
    else:
        a = above[-1]
        t_comp = ty[a] + (cbh[a] - C_TARGET) / (cbh[a] - cbh[a + 1]) * (ty[a + 1] - ty[a])
    first_below = None
    for a in range(len(ty) - 1):
        if cbh[a] >= C_TARGET > cbh[a + 1]:
            first_below = float(ty[a] + (cbh[a] - C_TARGET) / (cbh[a] - cbh[a + 1]) * (ty[a + 1] - ty[a]))
            break
    # mass in the rock at shutdown and at the start (fractures + matrix pore water + sorbed), from the fields
    m = flopy.utils.HeadFile(str(ws / "gwt.cim"), text="CIM")
    vol = delta * delta * (C.TOP - C.BOT)

    def mass(t):
        cm, ci = u.get_data(totim=t)[0], m.get_data(totim=t)[0]
        return float((cm.sum() * C.TH_F + ci.sum() * (C.TH_M + C.RHOB * C.KD)) * vol)
    up = np.repeat(np.repeat(c0, r, axis=0), r, axis=1)
    m0 = float(up.sum() * (C.TH_F + C.TH_M + C.RHOB * C.KD) * vol)
    m_off = mass(times[i_off])
    m_end = mass(times[-1])
    cm_off = u.get_data(totim=times[i_off])[0]
    m_off_fracture_water_only = float(cm_off.sum() * C.TH_F * vol)
    m_off_no_sorbed = float((cm_off.sum() * C.TH_F + m.get_data(totim=times[i_off])[0].sum() * C.TH_M) * vol)
    lst = (ws / "gwt.lst").read_text()
    blk = lst[lst.rfind("MASS BUDGET FOR ENTIRE MODEL"):]
    import re
    out_blk = blk[blk.index("OUT:"):]
    chd_out = float(re.search(r"^\s*CHD =\s*([-+0-9.Ee]+)", out_blk, re.M).group(1))
    wel_out = float(re.search(r"^\s*WEL =\s*([-+0-9.Ee]+)", out_blk, re.M).group(1))
    hf = flopy.utils.HeadFile(str(ws / "gwf.hds"))
    hmin = float(min(hf.get_data(totim=t).min() for t in hf.get_times()))
    hf.close()
    res = {
        "mass_removed_kg": removed * 1e-6,
        "mass_left_at_shutdown_kg": m_off * 1e-6,
        "c_ew1_shutdown_ug_L": float(cbh[i_off]),
        "c_ew1_rebound_peak_ug_L": float(cbh[i_off:].max()),
        "t_compliance_yr": t_comp,
        "_t_peak_yr": float(ty[i_off + int(np.argmax(cbh[i_off:]))]),
        "_c_ew1_end": float(cbh[-1]), "_c_ew1_start": float(up[sl].mean()), "_c_ew1_min_during_pumping": float(cbh[:i_off + 1].min()),
        "_first_time_below_target_yr": first_below,
        "_mass_initial_kg": m0 * 1e-6, "_head_min": hmin, "_runtime_s": rt,
        "_c_ew1_min_after_shutdown": float(cbh[i_off + 1:].min()), "_c_min_anywhere": cmin,
        "_mass_end_kg": m_end * 1e-6, "_chd_out_total_kg": chd_out * 1e-6, "_well_out_total_kg": wel_out * 1e-6,
        "_balance_residual_kg": (m0 - m_end - chd_out - wel_out) * 1e-6,
        "_mass_left_fracture_water_only_kg": m_off_fracture_water_only * 1e-6,
        "_mass_left_without_sorbed_kg": m_off_no_sorbed * 1e-6,
        "_c_ew1_every_3yr": [round(float(v), 2) for v in cbh[steps_per_year - 1::steps_per_year * 3]],
        "_budget_tail": blk[blk.find("IN - OUT"):blk.find("IN - OUT") + 160].split("\n")[0:3],
    }
    u.close()
    m.close()
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return res


KEYS = ["mass_removed_kg", "mass_left_at_shutdown_kg", "c_ew1_shutdown_ug_L", "c_ew1_rebound_peak_ug_L", "t_compliance_yr"]

if __name__ == "__main__":
    t0 = time.time()
    r = run()
    (HERE / "answer.json").write_text(json.dumps({k: (round(r[k], 4) if r[k] is not None else None) for k in KEYS}, indent=1))
    print(json.dumps(r, indent=1))
    print("wall time", round(time.time() - t0, 1), "s")
