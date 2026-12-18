"""MRD01 reference: pump-and-treat after a leaking lagoon is cut off (GWF + GWT, one layer).

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Writes answer.json next to this file.  `run(**opts)` is reused by traps/run_traps.py and verify.py.

Units: metres, days, concentrations in ug/L, so that model mass is in mg (ug/L x m3).
"""
import json
import os
import re
import shutil
import tempfile
import time
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

# ---------------------------------------------------------------- data of the request
LX, LY = 1000.0, 400.0            # m
DELTA = 5.0                       # m  -> 80 rows, 200 columns
THICK = 18.0                      # m, constant saturated thickness (top 18, bottom 0)
K_BG, K_CH = 6.0, 45.0            # m/d
H_W, H_E = 19.0, 15.5             # m
RCH = 0.0004                      # m/d
LEAK_Q = 12.0                     # m3/d over the whole footprint
LEAK_C = 20000.0                  # ug/L (20 mg/L)
T_LEAK = 2920.0                   # d (8 years of 365 d)
T_PUMP = 3650.0                   # d (10 years of 365 d)
NSTP = (160, 200)                 # 18.25 d steps
Q_WELL = 2.5 * 86.4               # 2.5 L/s -> 216 m3/d
PORO = 0.25
RHOB = 1700.0                     # 1.7 g/cm3 -> kg/m3
KD = 0.10 * 1.0e-3                # 0.10 L/kg -> m3/kg     (R = 1 + 1700*1e-4/0.25 = 1.68)
HALF_LIFE_D = 6.0 * 365.0         # 6 years of 365 d
AL, AT = 10.0, 1.0                # m
C_LIMIT = 50.0                    # ug/L at the monitoring well
XW, YW = 452.5, 187.5             # extraction well EW-1 (x east of the west edge, y north of the south edge)
XM, YM = 702.5, 187.5             # monitoring well MW-4


def tmp_base():
    """Folder for throw-away run directories: $RD_TMP if it exists, else the system temp folder."""
    d = os.environ.get("RD_TMP")
    return d if d and os.path.isdir(d) else tempfile.gettempdir()


def channel_mask(xc, ys):
    """Gravel channel: 200 < y < 260 m west of x = 500 m, 160 < y < 220 m east of it (y from the south edge)."""
    X, Y = np.meshgrid(xc, ys)
    return ((X < 500.0) & (Y > 200.0) & (Y < 260.0)) | ((X > 500.0) & (Y > 160.0) & (Y < 220.0))


def run(refine=1, ts_factor=1, scheme="TVD", source="rch", kd=KD, rhob=RHOB, xt3d_off=False, keep=False, ws=None,
        leak_as_well=False, leak_c=LEAK_C, delta0=DELTA, mst_keywords=True):
    """Build and run; return the three keys and diagnostics.  refine=2 halves the cell size, ts_factor=2 the steps."""
    delta = delta0 / refine
    nrow, ncol = int(round(LY / delta)), int(round(LX / delta))
    ws = Path(ws or tempfile.mkdtemp(prefix="mrd01_", dir=tmp_base()))
    ws.mkdir(parents=True, exist_ok=True)
    lam = np.log(2.0) / HALF_LIFE_D
    nstp1, nstp2 = NSTP[0] * ts_factor, NSTP[1] * ts_factor
    xc = (np.arange(ncol) + 0.5) * delta
    ys = LY - (np.arange(nrow) + 0.5) * delta                     # y of the row centres, row 1 is the north row
    sim = flopy.mf6.MFSimulation(sim_name="mrd01", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(T_LEAK, nstp1, 1.0), (T_PUMP, nstp2, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=1e-6,
                               outer_maximum=200, inner_maximum=500, linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=delta, delc=delta, top=THICK, botm=0.0,
                            length_units="meters")
    k = np.where(channel_mask(xc, ys), K_CH, K_BG)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    chd = [((0, i, 0), H_W) for i in range(nrow)] + [((0, i, ncol - 1), H_E) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD")
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH, pname="RCH")
    # lagoon footprint 140 < x < 180, 160 < y < 200
    lag = [(0, i, j) for i in range(nrow) for j in range(ncol) if 140 < xc[j] < 180 and 160 < ys[i] < 200]
    assert abs(len(lag) * delta * delta - 1600.0) < 1e-6
    if refine == 1 and delta0 == 5.0:
        assert len(lag) == 64 and min(c[1] for c in lag) == 40 and max(c[1] for c in lag) == 47      # rows 41-48
        assert min(c[2] for c in lag) == 28 and max(c[2] for c in lag) == 35                         # columns 29-36
        assert int(channel_mask(xc, ys).sum()) == 12 * 100 + 12 * 100
    leak_rate = LEAK_Q / 1600.0                                   # 0.0075 m/d on top of the natural recharge

    def cells_of(x, y):
        """Cells of the current grid that make up the 5-m cell of the request containing (x, y)."""
        return [(0, i, j) for i in range(nrow) for j in range(ncol)
                if abs(xc[j] - x) < delta0 / 2 and abs(ys[i] - y) < delta0 / 2]
    wcells, mcells = cells_of(XW, YW), cells_of(XM, YM)
    if refine == 1 and delta0 == 5.0:
        assert wcells == [(0, 42, 90)] and mcells == [(0, 42, 140)]                                   # row 43, col 91 / 141
    if source == "rch":
        if leak_as_well:                                           # alternative formulation: injection wells
            spd = {0: [(c, leak_rate * delta * delta, leak_c) for c in lag], 1: []}
            flopy.mf6.ModflowGwfwel(gwf, stress_period_data=spd, auxiliary=["CONCENTRATION"], pname="LEAK",
                                    filename="gwf.leak.wel")
        else:
            spd = {0: [(c, leak_rate, leak_c) for c in lag], 1: []}
            flopy.mf6.ModflowGwfrch(gwf, stress_period_data=spd, auxiliary=["CONCENTRATION"], pname="LEAK",
                                    filename="gwf.leak.rch")
    else:                                                          # trap: the water leaks, the solute is a CNC
        spd = {0: [(c, leak_rate) for c in lag], 1: []}
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=spd, pname="LEAK", filename="gwf.leak.rch")
    qw = Q_WELL / len(wcells)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [(c, -qw) for c in wcells]}, pname="EW",
                            filename="gwf.ew.wel")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    # ---- transport
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=1e-6,
                                outer_maximum=100, inner_maximum=500, linear_acceleration="BICGSTAB")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=nrow, ncol=ncol, delr=delta, delc=delta, top=THICK, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, diffc=0.0, xt3d_off=xt3d_off)
    if mst_keywords:
        flopy.mf6.ModflowGwtmst(gwt, porosity=PORO, sorption="LINEAR", bulk_density=rhob, distcoef=kd,
                                first_order_decay=True, decay=lam, decay_sorbed=lam)
    else:                                                          # trap: arrays given, option keywords missing
        flopy.mf6.ModflowGwtmst(gwt, porosity=PORO, bulk_density=rhob, distcoef=kd, decay=lam, decay_sorbed=lam)
    if source == "rch":
        flopy.mf6.ModflowGwtssm(gwt, sources=[("LEAK", "AUX", "CONCENTRATION")])
    else:
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data={0: [(c, leak_c) for c in lag], 1: []}, pname="CNC")
        flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    rt = time.time() - t0
    assert ok, f"MF6 failed in {ws}"
    # ---- extraction
    ucn = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    times = np.array(ucn.get_times())
    cmw = np.array([np.mean([ucn.get_data(totim=t)[c] for c in mcells]) for t in times])
    cbc = flopy.utils.CellBudgetFile(str(ws / "gwt.cbc"), precision="double")
    kk = cbc.get_kstpkper()
    dts = np.diff(np.concatenate([[0.0], cbc.get_times()]))
    removed_mg, last_rate = 0.0, 0.0
    wnodes = [c[1] * ncol + c[2] + 1 for c in wcells]
    for (ks, kp), dt in zip(kk, dts):
        if kp == 0:
            continue
        r = cbc.get_data(kstpkper=(ks, kp), text="SOURCE-SINK MIX")[0]
        q = r["q"][np.isin(r["node"], wnodes) & (r["q"] < 0)].sum()
        removed_mg += -q * dt
        last_rate = -q
    # cumulative budget of the listing file (independent of the binary budget)
    lst = (ws / "gwt.lst").read_text()
    blk = lst[lst.rfind("MASS BUDGET FOR ENTIRE MODEL"):]
    inn, out = blk[blk.index("IN:"):blk.index("OUT:")], blk[blk.index("OUT:"):]

    def cum(txt, name, pak):
        m = re.search(r"^\s*%s =\s*([-+0-9.Ee]+)\s+%s =\s*[-+0-9.Ee]+\s+%s\s*$" % (name, name, pak), txt, re.M)
        return float(m.group(1)) if m else float("nan")
    lst_well_mg = cum(out, "WEL", "SSM_EW")
    chd_out_mg = cum(out, "CHD", "SSM_CHD")
    decay_mg = (cum(out, "DECAY-AQUEOUS", "MST") + cum(out, "DECAY-SORBED", "MST")) if mst_keywords else 0.0
    if source != "rch":
        m = re.search(r"^\s*CNC =\s*([-+0-9.Ee]+)", inn, re.M)
        m2 = re.search(r"^\s*CNC =\s*([-+0-9.Ee]+)", out, re.M)
        leak_in_mg = float(m.group(1)) - float(m2.group(1))
    else:
        m = re.search(r"^\s*(?:RCH|WEL) =\s*([-+0-9.Ee]+)\s+\S+ =\s*[-+0-9.Ee]+\s+SSM_LEAK\s*$", inn, re.M)
        leak_in_mg = float(m.group(1))
    assert abs(lst_well_mg - removed_mg) <= 1e-6 * max(1.0, removed_mg), (lst_well_mg, removed_mg)
    # time to the limit at the monitoring well, counted from the start of pumping, linear between saved steps
    tp = times - T_LEAK
    i0 = int(np.argmin(np.abs(tp)))
    t_clean = None
    for a in range(i0, len(tp) - 1):
        if cmw[a] >= C_LIMIT > cmw[a + 1]:
            t_clean = tp[a] + (cmw[a] - C_LIMIT) / (cmw[a] - cmw[a + 1]) * (tp[a + 1] - tp[a])
    assert np.all(cmw[np.searchsorted(tp, t_clean or 0.0) + 1:] < C_LIMIT)       # stays below afterwards
    cend = ucn.get_data(totim=times[-1])
    stored_mg = float(np.sum(cend * delta * delta * THICK * (PORO + (kd * rhob if mst_keywords else 0.0))))
    hf = flopy.utils.HeadFile(str(ws / "gwf.hds"))
    hds = hf.get_data()
    hf.close()
    res = {
        "mass_removed_kg": removed_mg * 1e-6,
        "conc_mw4_start_ug_L": float(cmw[i0]),
        "t_below_limit_yr": None if t_clean is None else float(t_clean / 365.0),
        "_conc_mw_end": float(cmw[-1]), "_conc_mw_max_during_pumping": float(cmw[i0:].max()),
        "_conc_well_end": last_rate / Q_WELL,
        "_last_rate_times_T_kg": last_rate * T_PUMP * 1e-6,
        "_all_sinks_kg": (lst_well_mg + chd_out_mg) * 1e-6,
        "_leak_in_kg": leak_in_mg * 1e-6, "_chd_out_kg": chd_out_mg * 1e-6, "_decay_kg": decay_mg * 1e-6,
        "_stored_end_kg": stored_mg * 1e-6, "_runtime_s": rt,
        "_head_well": float(np.mean([hds[c] for c in wcells])), "_head_min": float(hds.min()),
        "_listing_warnings": [ln.strip() for ln in lst.splitlines() if "WARNING" in ln][:6],
    }
    res["_balance_residual_kg"] = (res["_leak_in_kg"] - res["mass_removed_kg"] - res["_chd_out_kg"]
                                   - res["_decay_kg"] - res["_stored_end_kg"])
    ucn.close()
    cbc.close()
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return res


KEYS = ["mass_removed_kg", "conc_mw4_start_ug_L", "t_below_limit_yr"]

if __name__ == "__main__":
    t0 = time.time()
    r = run()
    ans = {k: round(float(r[k]), 4) for k in KEYS}
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    print(json.dumps({k: (v if isinstance(v, list) else float(v) if v is not None else None) for k, v in r.items()}, indent=1))
    print("total wall time", round(time.time() - t0, 1), "s")
