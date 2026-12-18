"""XSI07 reference: sea-level rise in a head-controlled confined coastal aquifer with a seasonal sea level
(vertical cross-section; GWF + BUY + GWT; sea level as a time series on the seabed boundary).

    python model.py       writes answer.json  (sea-level rise by 2100 = 0.60 m: the value the solver has to ask for)
run(ws, **opt) is reused by verify.py and traps/run_traps.py.
"""
import csv
import json
import re
import time
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parents[1] / "inputs" / "XSI07"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

# ---- values stated in the request -------------------------------------------------------------------------
X_OFF, X_ON = 300.0, 1500.0         # m offshore / onshore; x = 0 shoreline, positive inland
TOP, BOT = -6.0, -36.0              # m
KH, ANIS = 20.0, 10.0               # m/d ; Kh / Kv
POR = 0.30
AL, ATH, ATV = 10.0, 1.0, 0.5       # m
DIFF = 1.0e-9 * 86400.0             # m2/d
C_SEA = 18.0                        # g/L TDS of the sound
C_OCEAN, RHO_OCEAN = 35.0, 1025.0   # ocean water (defines the density law, linear from 1000 kg/m3 at 0 g/L)
LEAKANCE = 0.25 / 0.25              # 1/d: 0.25 m of seabed sediment with Kv 0.25 m/d
H_CANAL = 1.3                       # m, canal at the inland end
YEAR = 365.0
T_SPIN = 60.0                       # years before 1 January 2025 (1965 to 2024)
X_FINE, DX_COARSE = 600.0, 50.0     # m: 10-m columns up to x = 600 m, 50-m columns from there to the canal
T_FUT = 75.0                        # 2025 -> 2100
SLR_2100 = 0.60                     # m  (NOT in the request: the answer to the solver's question)
C_LIMIT = 1.0                       # g/L at W12


def read_inputs():
    rows = list(csv.DictReader(open(INPUTS / "sea_level_seasonal.csv")))
    assert [int(r["month"]) for r in rows] == list(range(1, 13))
    anom_m = np.array([float(r["sea_level_anomaly_cm"]) for r in rows]) / 100.0     # cm -> m
    assert abs(anom_m.sum()) < 1e-12
    pz = {r["name"]: (float(r["x_m_inland_of_shoreline"]), float(r["screen_elevation_m"]))
          for r in csv.DictReader(open(INPUTS / "piezometers.csv"))}
    return anom_m, pz


def sea_level_series(slr, anom_m, t_spin=T_SPIN, t_fut=T_FUT, seasonal=True, ramp="linear", anom_scale=1.0):
    """Monthly mean sea level (m): seasonal anomaly + rise.  The rise grows linearly from 0 on 1 January 2025 to slr
    on 1 January 2100; each month takes the rise at its middle."""
    nmon = int(round((t_spin + t_fut) * 12))
    s = np.zeros(nmon)
    for m in range(nmon):
        yr = (m + 0.5) / 12.0 - t_spin                      # years after 1 January 2025 at mid-month
        if ramp == "linear":
            rise = slr * min(max(yr, 0.0), t_fut) / t_fut
        else:                                               # "step": the full rise from 2025 on (TRAP)
            rise = slr if yr > 0 else 0.0
        s[m] = rise + (anom_scale * anom_m[m % 12] if seasonal else 0.0)
    return s


def build(ws, slr=SLR_2100, dx=10.0, nlay=30, steps_per_month=1, sea="ghb_density_elev", ssm_sea=True,
          rho_sea=None, inland="head", q_inland=None, dsp="ath2_set", ims="tight", scheme="TVD", seasonal=True,
          ramp="linear", anom_scale=1.0, t_spin=T_SPIN, sea_cnc=False, months_per_step=None, xt3d_off=False,
          dx_coarse=DX_COARSE):
    # (run() accepts report_mf6_head=True: TRAP, the MF6 head at W12 reported as if it were the freshwater head)
    anom_m, pz = read_inputs()
    # columns: dx (10 m) from x = -300 m to x = 600 m, then dx_coarse (50 m) to the canal at x = 1,500 m
    n_fine = int(round((X_OFF + X_FINE) / dx))
    n_coarse = int(round((X_ON - X_FINE) / dx_coarse))
    delr = np.array([dx] * n_fine + [dx_coarse] * n_coarse)
    ncol = n_fine + n_coarse
    noff = int(round(X_OFF / dx))
    dz = (TOP - BOT) / nlay
    assert abs(delr.sum() - 1800.0) < 1e-9 and abs(dz * nlay - 30.0) < 1e-9
    if dx == 10.0 and dx_coarse == 50.0:
        assert ncol == 108 and n_fine == 90
    drhodc = (RHO_OCEAN - 1000.0) / C_OCEAN                 # kg/m3 per g/L
    if rho_sea is None:
        rho_sea = 1000.0 + drhodc * C_SEA                   # 1012.86 kg/m3 for the sound
    level = sea_level_series(slr, anom_m, t_spin, seasonal=seasonal, ramp=ramp, anom_scale=anom_scale)
    nmon = len(level)
    month = YEAR / 12.0
    sim = flopy.mf6.MFSimulation(sim_name="xsi07", sim_ws=str(ws), exe_name=MF6)
    if months_per_step:                                     # coarse stepping (TRAP: e.g. 12 = yearly steps)
        nper = nmon // months_per_step
        pd = [(month * months_per_step, 1, 1.0)] * nper
    else:
        pd = [(month * nmon, nmon * steps_per_month, 1.0)]
    flopy.mf6.ModflowTdis(sim, nper=len(pd), perioddata=pd, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="flow", save_flows=True)
    if ims == "tight":
        imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                    inner_maximum=300, outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=[1e-7, "strict"])
    else:          # "default_closure"
        imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims", linear_acceleration="BICGSTAB", outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(imsf, ["flow"])
    botm = [TOP - dz * (k + 1) for k in range(nlay)]
    zc = np.array([TOP - dz * (k + 0.5) for k in range(nlay)])
    xc = -X_OFF + np.cumsum(delr) - delr / 2.0
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=TOP, botm=botm, length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=KH, k33=KH / ANIS)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, packagedata=[(0, drhodc, 0.0, "trans", "CONCENTRATION")])
    # ---- sea: the offshore top cells (seabed at -6 m), sea level as a stepwise monthly time series
    ts = [(m * month, float(level[m])) for m in range(nmon)] + [(nmon * month, float(level[-1]))]
    tsd = {"filename": "sea.ts", "time_series_namerecord": "sealevel", "interpolation_methodrecord": "stepwise", "timeseries": ts}
    cond = LEAKANCE * dx * 1.0
    if sea == "ghb_density_elev":
        g = [((0, 0, j), "sealevel", cond, C_SEA, rho_sea, TOP) for j in range(noff)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=g, auxiliary=["CONCENTRATION", "DENSITY", "ELEVATION"], pname="SEA", timeseries=tsd)
        aux = "CONCENTRATION"
    elif sea == "ghb_density":           # no ELEVATION aux (BUY assumes the cell-centre elevation)
        g = [((0, 0, j), "sealevel", cond, C_SEA, rho_sea) for j in range(noff)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=g, auxiliary=["CONCENTRATION", "DENSITY"], pname="SEA", timeseries=tsd)
        aux = "CONCENTRATION"
    elif sea == "ghb_conc_elev":         # alternative: density from the concentration aux
        g = [((0, 0, j), "sealevel", cond, C_SEA, TOP) for j in range(noff)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=g, auxiliary=["CONCENTRATION", "ELEVATION"], pname="SEA", timeseries=tsd)
        aux = "CONCENTRATION"
    elif sea == "ghb_no_density":        # TRAP: BUY does not know that the water above the seabed is salt water
        g = [((0, 0, j), "sealevel", cond, C_SEA) for j in range(noff)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=g, auxiliary=["TDS"], pname="SEA", timeseries=tsd)
        aux = "TDS"
    else:
        raise ValueError(sea)
    if inland == "head":
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((k, 0, ncol - 1), H_CANAL, 0.0) for k in range(nlay)],
                                auxiliary=["CONCENTRATION"], pname="CANAL")
    else:                                # TRAP: today's inflow held constant
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((k, 0, ncol - 1), q_inland / nlay, 0.0) for k in range(nlay)],
                                auxiliary=["CONCENTRATION"], pname="CANAL")
    jp1 = int(np.argmin(np.abs(xc - pz["P1"][0])))
    kp1 = int(np.argmin(np.abs(zc - pz["P1"][1])))
    jw = int(np.argmin(np.abs(xc - pz["W12"][0])))
    kw = nlay - 1                                           # W12 is screened at the base: bottom layer
    assert botm[kw] <= pz["W12"][1] <= botm[kw] + dz + 1e-9
    if dx == 10.0 and nlay == 30:
        assert abs(xc[jw] - pz["W12"][0]) < 1e-9 and abs(zc[kw] - pz["W12"][1]) < 1e-9 and abs(zc[kp1] - pz["P1"][1]) < 1e-9
    flopy.mf6.ModflowUtlobs(gwf, continuous={"p1.csv": [("p1", "HEAD", (kp1, 0, jp1)), ("w12", "HEAD", (kw, 0, jw))]},
                            filename="flow.obs", digits=12)
    n25 = int(round(t_spin * 12)) * steps_per_month          # last time step of 2024 (single-period runs)
    sv = [("HEAD", "LAST"), ("BUDGET", "LAST")] + ([] if months_per_step else [("BUDGET", "STEPS", n25)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="flow.hds", budget_filerecord="flow.cbc", saverecord=sv)

    gwt = flopy.mf6.ModflowGwt(sim, modelname="trans", save_flows=True)
    if ims == "tight":
        imst = flopy.mf6.ModflowIms(sim, filename="trans.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                    inner_maximum=300, outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-7, "strict"],
                                    under_relaxation="DBD", under_relaxation_theta=0.7, under_relaxation_kappa=0.1,
                                    under_relaxation_gamma=0.2, under_relaxation_momentum=0.0)
    else:
        imst = flopy.mf6.ModflowIms(sim, filename="trans.ims", linear_acceleration="BICGSTAB", outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(imst, ["trans"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=TOP, botm=botm, length_units="meters")
    c0 = np.zeros((nlay, 1, ncol))
    c0[:, :, :noff] = C_SEA                                 # start: sound water offshore, fresh water under the land
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    if dsp == "ath2_set":
        # full dispersion tensor (XT3D, the MF6 default); xt3d_off=True is the simplified formulation
        flopy.mf6.ModflowGwtdsp(gwt, alh=AL, alv=AL, ath1=ATH, ath2=ATV, atv=ATV, diffc=DIFF, xt3d_off=True if xt3d_off else None)
    else:                                # TRAP: MT3D-style three values, ATH2 defaults to ATH1
        flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=ATH, atv=ATV, diffc=DIFF)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    src = [("CANAL", "AUX", "CONCENTRATION")]
    if ssm_sea:
        src.append(("SEA", "AUX", aux))
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    if sea_cnc:                          # TRAP: sea cells held at the sound's TDS
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, 0, j), C_SEA) for j in range(noff)])
    obs = {"bottom.csv": [(f"b{j}", "CONCENTRATION", (nlay - 1, 0, j)) for j in range(noff, ncol)] +
           [("cw12", "CONCENTRATION", (kw, 0, jw))]}
    flopy.mf6.ModflowUtlobs(gwt, continuous=obs, filename="trans.obs", digits=12)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="trans.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="flow", exgmnameb="trans")
    return sim, dict(xc=xc, noff=noff, ncol=ncol, pz=pz, zc=zc, drhodc=drhodc, zw=float(pz["W12"][1]))


def toe(c_bottom, x):
    """x (m inland of the shoreline) where the bottom-layer TDS equals half the TDS of the sound (14 g/L): linear
    interpolation between cell centres, crossing farthest inland; nan if none on land."""
    thr = 0.5 * C_SEA
    for j in range(len(x) - 1, 0, -1):
        if c_bottom[j] < thr <= c_bottom[j - 1]:
            return float(x[j - 1] + (thr - c_bottom[j - 1]) / (c_bottom[j] - c_bottom[j - 1]) * (x[j] - x[j - 1]))
    return float("nan")


def run(ws, keep=False, report_mf6_head=False, **opt):
    ws = Path(ws)
    sim, g = build(ws, **opt)
    sim.write_simulation(silent=True)
    t0 = time.time()
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"MF6 failed in {ws}"
    t_spin = opt.get("t_spin", T_SPIN)
    o = np.genfromtxt(ws / "bottom.csv", delimiter=",", names=True)
    yr = o["time"] / YEAR - t_spin + 2025.0                      # calendar year at the end of each step
    x = g["xc"][g["noff"]:]
    cb = np.array([o[f"B{j}"] for j in range(g["noff"], g["ncol"])])   # (ncol_on, nstep)
    i25 = int(np.argmin(np.abs(yr - 2025.0)))
    assert abs(yr[i25] - 2025.0) < 1e-6 and abs(yr[-1] - 2100.0) < 1e-6
    toes = np.array([toe(cb[:, i], x) for i in range(len(yr))])
    xw = g["pz"]["W12"][0]
    cw = np.array([np.interp(xw, x, cb[:, i]) for i in range(len(yr))])
    t_exc = float("nan")
    for i in range(i25 + 1, len(yr)):
        if cw[i] > C_LIMIT >= cw[i - 1]:
            t_exc = float(yr[i - 1] + (C_LIMIT - cw[i - 1]) / (cw[i] - cw[i - 1]) * (yr[i] - yr[i - 1]))
            break
    p1 = np.genfromtxt(ws / "p1.csv", delimiter=",", names=True)
    yh = p1["time"] / YEAR - t_spin + 2025.0
    sel = (yh > 2024.0 + 1e-9) & (yh <= 2025.0 + 1e-9)           # the twelve months of 2024 (before the rise starts)
    h24 = p1["P1"][sel]
    # W12 pressure logger, 1 January 2100: equivalent freshwater head = z + p / (rho_f g).  MF6 reports the head of the
    # local water, h = z + p / (rho g), so h_f = h + (rho / rho_f - 1) (h - z) with rho from the simulated TDS of the cell
    # and z the logger elevation (-35.5 m, the centre of the bottom cell on the reference grid)
    hw = float(p1["W12"][-1])
    rho_w = 1000.0 + g["drhodc"] * float(o["CW12"][-1])
    hfw = hw + (rho_w / 1000.0 - 1.0) * (hw - g["zw"])
    ans = {"toe_2025_m": float(toes[i25]), "toe_advance_2100_m": float(toes[-1] - toes[i25]),
           "year_w12_exceeds": t_exc, "head_range_p1_2024_m": float(h24.max() - h24.min()),
           "fw_head_w12_2100_m": hw if report_mf6_head else hfw}
    q25 = None
    if opt.get("inland", "head") == "head" and not opt.get("months_per_step"):
        bud = flopy.utils.CellBudgetFile(str(ws / "flow.cbc"))
        q25 = float(bud.get_data(text="CHD", kstpkper=bud.get_kstpkper()[0])[0]["q"].sum())   # inflow from the canal, end of 2024
    lst = (ws / "flow.lst").read_text()
    pdis = [abs(float(v)) for v in re.findall(r"PERCENT DISCREPANCY =\s+([-\d.E+]+)", lst)]
    h = flopy.utils.HeadFile(str(ws / "flow.hds")).get_data()
    diag = {"mf6_seconds": round(time.time() - t0, 1), "flow_max_pct_discrepancy": max(pdis),
            "head_min_m": float(h.min()), "head_max_m": float(h.max()), "canal_inflow_2024_m3d": q25, "w12_tds_2025_gL": float(cw[i25]),
            "w12_tds_2100_gL": float(cw[-1]), "toe_2100_m": float(toes[-1]), "w12_mf6_head_2100_m": hw, "toe_10yr_before_2025_m": float(toes[int(np.argmin(np.abs(yr - 2015.0)))]),
            "toe_every_15yr_from_2025": [round(float(toes[int(np.argmin(np.abs(yr - (2025.0 + 15 * k))))]), 1) for k in range(6)]}
    if not keep:
        for p in ws.glob("*"):
            if p.suffix in (".hds", ".ucn", ".cbc", ".bud", ".grb"):
                p.unlink()
    return ans, diag


if __name__ == "__main__":
    t0 = time.time()
    ans, diag = run(HERE / "run")
    ans = {k: round(v, 4) for k, v in ans.items()}
    diag["workflow_seconds"] = round(time.time() - t0, 1)
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    (HERE / "run_summary.json").write_text(json.dumps({"answer": ans, "diagnostics": diag}, indent=1))
    print(json.dumps(ans), json.dumps(diag))
