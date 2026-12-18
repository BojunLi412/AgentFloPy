"""XSC07: writes the provided model (inputs/XSC07/model/) and plant_operation.csv.

Mill Brook and Ried Lake, metres and days, GWF + GWE. 2 layers, 24 rows x 40 columns of 50 m cells. The brook (SFR,
19 reaches) feeds the lake (LAK) through the mover, the lake spills over a weir into the outlet stream (SFR, 13
reaches) through the mover; SFE, LKE and MVE carry the heat. A plant takes its cooling water from the lake (LAK
WITHDRAWAL) and returns it warmed to the brook at reach 8 (SFR INFLOW with an SFE inflow temperature). Brook inflow,
brook temperature, plant flow and plant temperature are monthly time series. The provided run is the present
operation, 2026-2029 (4 stress periods of 365 d, 12 time steps each).
Planted on purpose:
 - existing_model_setting: the lake is held at its observed temperature (LKE STATUS CONSTANT with a monthly series).
   For a prediction the lake temperature has to be simulated (STATUS ACTIVE).
 - data_issue: the flow columns of plant_operation.csv are headed m3/s but hold L/s (45 to 95). The request states
   the brook flow (0.15 to 0.45 m3/s) and the plant's water right (0.12 m3/s), so the label cannot be right.
"""
import shutil
from pathlib import Path
import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
OUT = HERE.parent.parent / "inputs" / "XSC07"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NLAY, NROW, NCOL, D = 2, 24, 40, 50.0
BOT1, BOT2 = 30.0, 10.0
LS = 86.4
T_BG = 10.0
MONTH = 365.0 / 12.0
YEARS = 4
W = 86400.0                                  # J/d per W
BROOK_Q = [420, 450, 400, 330, 260, 200, 160, 150, 180, 250, 340, 400]          # L/s by month
BROOK_T = [3.0, 3.5, 6.0, 9.5, 13.0, 16.5, 18.5, 18.0, 15.0, 11.0, 7.0, 4.0]    # C
LAKE_OBS = [5.0, 5.0, 7.0, 10.5, 14.0, 17.5, 19.5, 19.5, 16.5, 12.5, 8.5, 6.0]  # C, observed (calibration)
PLANT_Q = [60, 60, 60, 60, 55, 50, 45, 45, 50, 60, 60, 60]                      # L/s, present
PLANT_T = [22.0, 22.0, 23.0, 25.0, 27.0, 29.0, 30.0, 30.0, 28.0, 25.0, 23.0, 22.0]
PLAN_Q = [95, 95, 95, 90, 85, 80, 75, 75, 80, 90, 95, 95]                       # L/s, planned
PLAN_T = [24.0, 24.0, 25.0, 27.0, 29.0, 31.0, 32.0, 32.0, 30.0, 27.0, 25.0, 24.0]
IBROOK, IOUT = 7, 9                          # brook in row 8, outlet stream in row 10
LAKE_C, LAKE_AX = (23.5, 9.5), (4.2, 3.6)    # centre (column, row; 0-based fractional) and half axes in cells
WELL = (0, 10, 33)                           # supply well: layer 1, row 11, column 34
PLANT_REACH = 7                              # outfall on reach 8
IMS_F = dict(complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-4, "strict"], outer_maximum=200,
             inner_maximum=300, linear_acceleration="bicgstab")
IMS_E = dict(outer_dvclose=1e-5, inner_dvclose=1e-6, rcloserecord=[10.0, "strict"], outer_maximum=200, inner_maximum=300,
             linear_acceleration="bicgstab", under_relaxation="dbd", under_relaxation_theta=0.7, under_relaxation_kappa=0.1,
             under_relaxation_gamma=0.2, under_relaxation_momentum=0.0)


def geometry():
    jj, ii = np.meshgrid(np.arange(NCOL), np.arange(NROW))
    rho2 = ((jj - LAKE_C[0]) / LAKE_AX[0]) ** 2 + ((ii - LAKE_C[1]) / LAKE_AX[1]) ** 2
    lake = rho2 <= 1.0
    top = np.where(lake, np.round(44.0 + 4.0 * rho2, 2), 52.0)
    return lake, top


def kfields():
    from scipy.ndimage import gaussian_filter
    rng = np.random.default_rng(707)
    f1 = gaussian_filter(rng.standard_normal((NROW, NCOL)), 3.0, mode="reflect"); f1 = (f1 - f1.mean()) / f1.std()
    f2 = gaussian_filter(rng.standard_normal((NROW, NCOL)), 4.0, mode="reflect"); f2 = (f2 - f2.mean()) / f2.std()
    return np.stack([np.round(40.0 * np.exp(0.35 * f1), 2), np.round(10.0 * np.exp(0.25 * f2), 2)])


def ts_monthly(vals, years, factor=1.0):
    out = [(m * MONTH, vals[m % 12] * factor) for m in range(12 * years)]
    out.append((12 * years * MONTH, vals[0] * factor))
    return out


def build(ws, years=YEARS, lake_status="constant", strt=None, tstrt=None, lake_stage=49.2, lake_t=T_BG, sfr_t=None):
    lake, top = geometry()
    k = kfields()
    sim = flopy.mf6.MFSimulation(sim_name="ried", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", start_date_time="2026-01-01", nper=years, perioddata=[(365.0, 12, 1.0)] * years)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", **IMS_F)
    imse = flopy.mf6.ModflowIms(sim, filename="gwe.ims", **IMS_E)
    sim.register_ims_package(imsf, ["gwf"])
    sim.register_ims_package(imse, ["gwe"])
    dkw = dict(length_units="meters", nlay=NLAY, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=top,
               botm=np.stack([np.full((NROW, NCOL), BOT1), np.full((NROW, NCOL), BOT2)]))
    flopy.mf6.ModflowGwfdis(gwf, **dkw)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=k, k33=k / 10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=(strt if strt is not None else 49.0))
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0], ss=1.0e-5, sy=0.20, transient={0: True})
    chd = [[(l, i, 0), 50.0, T_BG] for l in range(NLAY) for i in range(NROW)] + \
          [[(l, i, NCOL - 1), 46.5, T_BG] for l in range(NLAY) for i in range(NROW)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["TEMPERATURE"], stress_period_data=chd, pname="regional")
    flopy.mf6.ModflowGwfrcha(gwf, auxiliary=["TEMPERATURE"], recharge=300.0 / 1000.0 / 365.0, aux=[T_BG], pname="rch")
    flopy.mf6.ModflowGwfwel(gwf, boundnames=True, stress_period_data=[[WELL, -30.0 * LS, "supply"]], pname="well")
    # ---- brook (reaches 1-19, row 8, columns 1-19) and outlet stream (reaches 20-32, row 10, columns 28-40)
    pk, cn = [], []
    nb = 19
    for n in range(nb):
        rtp = 50.6 - 1.4 * (n + 0.5) / nb
        pk.append([n, (0, IBROOK, n), D, 3.0, 1.4 / (nb * D), round(rtp, 3), 0.5, 0.5, 0.035, 1 if n in (0, nb - 1) else 2, 1.0, 0, "brook"])
        cn.append([n] + ([n - 1] if n > 0 else []) + ([-(n + 1)] if n < nb - 1 else []))
    no = 13
    for m in range(no):
        n = nb + m
        rtp = 48.6 - 2.0 * (m + 0.5) / no
        pk.append([n, (0, IOUT, 27 + m), D, 3.0, 2.0 / (no * D), round(rtp, 3), 0.5, 0.5, 0.035, 1 if m in (0, no - 1) else 2, 1.0, 0, "outlet"])
        cn.append([n] + ([n - 1] if m > 0 else []) + ([-(n + 1)] if m < no - 1 else []))
    sfr_ts = {"filename": "gwf.sfr.ts", "timeseries": [(a[0], a[1], b[1]) for a, b in zip(ts_monthly(BROOK_Q, years, LS), ts_monthly(PLANT_Q, years, LS))],
              "time_series_namerecord": ["brook_q", "plant_q"], "interpolation_methodrecord": ["stepwise", "stepwise"]}
    flopy.mf6.ModflowGwfsfr(gwf, time_conversion=86400.0, length_conversion=1.0, boundnames=True, mover=True, nreaches=nb + no,
                            packagedata=pk, connectiondata=cn, timeseries=sfr_ts,
                            perioddata={0: [[0, "inflow", "brook_q"], [PLANT_REACH, "inflow", "plant_q"]]},
                            budget_filerecord="gwf.sfr.bud", stage_filerecord="gwf.sfr.stg", pname="sfr")
    # ---- lake on top of layer 1; weir outlet; plant intake as withdrawal
    lcells = [(i, j) for i in range(NROW) for j in range(NCOL) if lake[i, j]]
    conn = [[0, n, (0, i, j), "VERTICAL", 0.05, 0.0, 0.0, 0.0, 0.0] for n, (i, j) in enumerate(lcells)]
    lak_ts = {"filename": "gwf.lak.ts", "timeseries": ts_monthly(PLANT_Q, years, LS), "time_series_namerecord": "plant_q",
              "interpolation_methodrecord": "stepwise"}
    flopy.mf6.ModflowGwflak(gwf, time_conversion=86400.0, length_conversion=1.0, boundnames=True, mover=True, nlakes=1, noutlets=1,
                            packagedata=[[0, lake_stage, len(conn), "ried_lake"]], connectiondata=conn,
                            outlets=[[0, 0, -1, "WEIR", 49.0, 2.0, 0.0, 0.0]], timeseries=lak_ts,
                            perioddata={0: [[0, "withdrawal", "plant_q"]]},
                            budget_filerecord="gwf.lak.bud", stage_filerecord="gwf.lak.stg", pname="lak")
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=2, maxpackages=2, packages=[["sfr"], ["lak"]],
                            perioddata={0: [["sfr", nb - 1, "lak", 0, "FACTOR", 1.0], ["lak", 0, "sfr", nb, "FACTOR", 1.0]]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    # ---- heat
    flopy.mf6.ModflowGwedis(gwe, **dkw)
    flopy.mf6.ModflowGweic(gwe, strt=(tstrt if tstrt is not None else T_BG))
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    flopy.mf6.ModflowGwecnd(gwe, alh=5.0, ath1=0.5, ath2=0.05, atv=0.05, ktw=0.58 * W, kts=2.5 * W)
    flopy.mf6.ModflowGweest(gwe, porosity=0.25, heat_capacity_solid=840.0, density_solid=2650.0)
    flopy.mf6.ModflowGwessm(gwe, sources=[("regional", "AUX", "TEMPERATURE"), ("rch", "AUX", "TEMPERATURE")])
    st = sfr_t if sfr_t is not None else [T_BG] * (nb + no)
    sfe_ts = {"filename": "gwe.sfe.ts", "timeseries": [(a[0], a[1], b[1]) for a, b in zip(ts_monthly(BROOK_T, years), ts_monthly(PLANT_T, years))],
              "time_series_namerecord": ["brook_t", "plant_t"], "interpolation_methodrecord": ["stepwise", "stepwise"]}
    flopy.mf6.ModflowGwesfe(gwe, flow_package_name="sfr", packagedata=[[n, st[n], 1.5 * W, 0.5] for n in range(nb + no)],
                            timeseries=sfe_ts, reachperioddata={0: [[0, "inflow", "brook_t"], [PLANT_REACH, "inflow", "plant_t"]]},
                            temperature_filerecord="gwe.sfe.ucn", budget_filerecord="gwe.sfe.bud", pname="sfe")
    lpd = None
    lke_ts = None
    if lake_status == "constant":
        lke_ts = {"filename": "gwe.lke.ts", "timeseries": ts_monthly(LAKE_OBS, years), "time_series_namerecord": "lake_obs",
                  "interpolation_methodrecord": "stepwise"}
        lpd = {0: [[0, "status", "constant"], [0, "temperature", "lake_obs"]]}
    flopy.mf6.ModflowGwelke(gwe, flow_package_name="lak", packagedata=[[0, lake_t, 1.5 * W, 0.5]], timeseries=lke_ts,
                            lakeperioddata=lpd, temperature_filerecord="gwe.lke.ucn", budget_filerecord="gwe.lke.bud", pname="lke")
    flopy.mf6.ModflowGwemve(gwe)
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", budget_filerecord="gwe.cbc",
                           saverecord=[("TEMPERATURE", "ALL"), ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    return sim, dict(lcells=lcells, nb=nb, no=no)


def spin_up(years=12):
    """present operation with a free lake temperature: state of a 1 January (heads, lake stage, temperatures)."""
    ws = HERE / "_spinup"
    if ws.exists():
        shutil.rmtree(ws)
    sim, info = build(ws, years=years, lake_status="active")
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, buf[-8:]
    rd = lambda f, txt: flopy.utils.HeadFile(ws / f, text=txt)
    hf = rd("gwf.hds", "HEAD"); h = hf.get_data(totim=hf.get_times()[-1]); hf.close()
    tf = rd("gwe.ucn", "TEMPERATURE"); t = tf.get_data(totim=tf.get_times()[-1]); tf.close()
    sf = rd("gwf.lak.stg", "STAGE"); stg = sf.get_alldata()[:, 0, 0, 0]; sf.close()
    lf = rd("gwe.lke.ucn", "TEMPERATURE"); lt = lf.get_alldata()[:, 0, 0, 0]; lf.close()
    ef = rd("gwe.sfe.ucn", "TEMPERATURE"); et = ef.get_alldata()[-1, 0, 0, :]; ef.close()
    shutil.rmtree(ws, ignore_errors=True)
    print("spin-up lake stage, last year:", np.round(stg[-12:], 3))
    print("spin-up lake temperature, last year:", np.round(lt[-12:], 2), " a year earlier (Dec):", round(float(lt[-13]), 2))
    return np.round(h, 4), np.round(t, 4), round(float(stg[-1]), 4), round(float(lt[-1]), 3), [round(float(x), 3) for x in et]


def main():
    h, t, stage, lt, et = spin_up()
    ws = OUT / "model"
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    sim, info = build(ws, strt=h, tstrt=t, lake_stage=stage, lake_t=lt, sfr_t=et)
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, buf[-8:]
    for p in ws.iterdir():
        if p.suffix in (".hds", ".cbc", ".ucn", ".grb", ".lst", ".bud", ".stg"):
            p.unlink()
    with open(OUT / "plant_operation.csv", "w") as f:
        f.write("month,present_flow_m3_per_s,present_discharge_temp_C,planned_flow_m3_per_s,planned_discharge_temp_C\n")
        for m in range(12):
            f.write(f"{m + 1},{PLANT_Q[m]},{PLANT_T[m]:.1f},{PLAN_Q[m]},{PLAN_T[m]:.1f}\n")
    size = sum(p.stat().st_size for p in OUT.rglob("*") if p.is_file())
    print("inputs written,", round(size / 1e6, 2), "MB; lake cells", len(info["lcells"]), "start stage", stage, "start lake T", lt)


if __name__ == "__main__":
    main()
