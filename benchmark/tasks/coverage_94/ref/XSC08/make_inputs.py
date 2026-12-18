"""XSC08: writes the provided simulation (inputs/XSC08/model/) and basin_operation.csv.

Managed aquifer recharge of reclaimed water through an infiltration basin. Metres and days, GWF + GWE.
Regional model (gwf_reg, gwe_reg): 2 layers, 30 rows x 40 columns of 50 m; river (RIV) on the east edge, fixed head on
the west edge, recharge. Its cells of rows 13-18, columns 15-20 are inactive and replaced by the refined inset model
(gwf_site, gwe_site): 2 layers, 30 x 30 cells of 10 m, joined to the regional model by a GWF-GWF and a GWE-GWE exchange.
The basin (6 x 10 inset cells = 60 m x 100 m) is represented with UZF (unsaturated zone below the basin floor) and UZE.
The provided run is the operation as permitted: 20 L/s all year on the whole basin, 2026-2030 (5 stress periods of
365 d, 12 time steps), basin flow and water temperature as monthly time series. (The request adds that the southern
half of the basin goes out of service on 1 January 2028; that is not in the provided files.) Starting heads are the natural steady state (no
basin); the ground starts at 11 C.
Planted on purpose (existing_model_setting): the time series of the basin loading rate (gwf_site.uzf.ts) has METHODS
linear. For the permitted, constant rate this makes no difference. For an on/off schedule whose monthly values hold for
whole months it is wrong: MF6 then uses the time-step average of the straight line between two month starts, so the
basin would already receive half the winter rate in September and only half in March, and the months in which the
rate exceeds the infiltration capacity change. The method has to be stepwise.
"""
import shutil
from pathlib import Path
import numpy as np
import flopy
from flopy.utils.lgrutil import Lgr

HERE = Path(__file__).resolve().parent
OUT = HERE.parent.parent / "inputs" / "XSC08"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NLAY, NROW, NCOL, D = 2, 30, 40, 50.0
TOP, BOT1, BOT2 = 30.0, 10.0, 0.0
R0, R1, C0, C1 = 12, 18, 14, 20             # inset replaces regional rows 13-18, columns 15-20 (0-based slices)
NCPP = 5
T_BG = 11.0
LS = 86.4
MONTH = 365.0 / 12.0
YEARS = 5
W = 86400.0
BASIN_ROWS, BASIN_COLS = range(10, 20), range(12, 18)       # inset cells of the basin: rows 11-20, columns 13-18
BASIN_AREA = 6000.0
VKS = 1.00
WATER_T = [13.0, 13.0, 14.0, 16.0, 19.0, 22.0, 24.0, 24.0, 22.0, 19.0, 16.0, 14.0]      # C, reclaimed water by month
Q_PERMIT = [20.0] * 12                                                                  # L/s
Q_WINTER = [45.0, 45.0, 45.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 45.0, 45.0, 45.0]          # L/s, alternative
MW1 = (0, 14, 21)                           # monitoring well MW-1: regional model, layer 1, row 15, column 22
IMS_F = dict(complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-4, "strict"], outer_maximum=300,
             inner_maximum=500, linear_acceleration="bicgstab")
IMS_E = dict(outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=[1.0, "strict"], outer_maximum=200, inner_maximum=500,
             linear_acceleration="bicgstab")


def kfields():
    from scipy.ndimage import gaussian_filter
    rng = np.random.default_rng(808)
    f1 = gaussian_filter(rng.standard_normal((NROW, NCOL)), 3.0, mode="reflect"); f1 = (f1 - f1.mean()) / f1.std()
    f2 = gaussian_filter(rng.standard_normal((NROW, NCOL)), 4.0, mode="reflect"); f2 = (f2 - f2.mean()) / f2.std()
    return np.stack([np.round(25.0 * np.exp(0.30 * f1), 2), np.round(5.0 * np.exp(0.25 * f2), 2)])


def ts_monthly(vals, years, factor=1.0):
    out = [(m * MONTH, vals[m % 12] * factor) for m in range(12 * years)]
    out.append((12 * years * MONTH, vals[0] * factor))
    return out


def build(ws, years=YEARS, basin=True, uze_status="active", strt_reg=None, strt_site=None, q_ls=Q_PERMIT, steps=12, transient=True,
          rate_method="linear"):
    k = kfields()
    idom = np.ones((NLAY, NROW, NCOL), dtype=int)
    idom[:, R0:R1, C0:C1] = 0
    lgr = Lgr(NLAY, NROW, NCOL, np.full(NCOL, D), np.full(NROW, D), TOP, np.array([BOT1, BOT2]), idom, ncpp=NCPP, ncppl=[1, 1])
    nlc, nrc, ncc = lgr.get_shape()
    delrc, delcc = lgr.get_delr_delc()
    xoc, yoc = lgr.get_lower_left()
    assert (nlc, nrc, ncc) == (2, 30, 30) and abs(delrc[0] - 10.0) < 1e-9
    kc = np.repeat(np.repeat(k[:, R0:R1, C0:C1], NCPP, axis=1), NCPP, axis=2)
    sim = flopy.mf6.MFSimulation(sim_name="mar", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", start_date_time="2026-01-01", nper=years, perioddata=[(365.0, steps, 1.0)] * years)
    imsf = flopy.mf6.ModflowIms(sim, filename="flow.ims", **IMS_F)
    imse = flopy.mf6.ModflowIms(sim, filename="heat.ims", **IMS_E)
    stokw = dict(steady_state={0: True}) if not transient else dict(transient={0: True})
    # ---------------- regional model
    gr = flopy.mf6.ModflowGwf(sim, modelname="gwf_reg", save_flows=True, newtonoptions="NEWTON")
    dreg = dict(length_units="meters", nlay=NLAY, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=TOP, botm=[BOT1, BOT2], idomain=idom)
    flopy.mf6.ModflowGwfdis(gr, **dreg)
    flopy.mf6.ModflowGwfnpf(gr, icelltype=[1, 0], k=k, k33=k / 10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gr, strt=(strt_reg if strt_reg is not None else 20.0))
    flopy.mf6.ModflowGwfsto(gr, iconvert=[1, 0], ss=1.0e-5, sy=0.20, **stokw)
    chd = [[(l, i, 0), 21.5, T_BG] for l in range(NLAY) for i in range(NROW)]
    flopy.mf6.ModflowGwfchd(gr, auxiliary=["TEMPERATURE"], stress_period_data=chd, pname="west")
    riv = [[(0, i, NCOL - 1), round(18.0 - 0.5 * i / (NROW - 1), 4), 400.0, round(16.0 - 0.5 * i / (NROW - 1), 4), T_BG] for i in range(NROW)]
    flopy.mf6.ModflowGwfriv(gr, auxiliary=["TEMPERATURE"], stress_period_data=riv, pname="river")
    flopy.mf6.ModflowGwfrcha(gr, auxiliary=["TEMPERATURE"], recharge=200.0 / 1000.0 / 365.0, aux=[T_BG], pname="rch")
    flopy.mf6.ModflowGwfoc(gr, head_filerecord="gwf_reg.hds", budget_filerecord="gwf_reg.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    # ---------------- inset model
    gs = flopy.mf6.ModflowGwf(sim, modelname="gwf_site", save_flows=True, newtonoptions="NEWTON")
    dsite = dict(length_units="meters", nlay=nlc, nrow=nrc, ncol=ncc, delr=delrc, delc=delcc, top=TOP, botm=[BOT1, BOT2], xorigin=xoc, yorigin=yoc)
    flopy.mf6.ModflowGwfdis(gs, **dsite)
    flopy.mf6.ModflowGwfnpf(gs, icelltype=[1, 0], k=kc, k33=kc / 10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gs, strt=(strt_site if strt_site is not None else 20.0))
    flopy.mf6.ModflowGwfsto(gs, iconvert=[1, 0], ss=1.0e-5, sy=0.20, **stokw)
    bas = np.zeros((nrc, ncc), dtype=bool)
    for i in BASIN_ROWS:
        for j in BASIN_COLS:
            bas[i, j] = True
    assert bas.sum() * 100.0 == BASIN_AREA
    rch = np.where(bas, 0.0, 200.0 / 1000.0 / 365.0)
    flopy.mf6.ModflowGwfrcha(gs, auxiliary=["TEMPERATURE"], recharge=rch, aux=[T_BG], pname="rch")
    bcells = [(i, j) for i in BASIN_ROWS for j in BASIN_COLS]
    if basin:
        pk = [[n, (0, i, j), 1, -1, 0.25, VKS, 0.05, 0.30, 0.10, 3.5] for n, (i, j) in enumerate(bcells)]
        finf_ts = {"filename": "gwf_site.uzf.ts", "timeseries": ts_monthly(q_ls, years, LS / BASIN_AREA), "time_series_namerecord": "basin_rate",
                   "interpolation_methodrecord": rate_method}
        pd = {0: [[n, "basin_rate", 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] for n in range(len(bcells))]}
        flopy.mf6.ModflowGwfuzf(gs, nuzfcells=len(pk), ntrailwaves=15, nwavesets=150, packagedata=pk, perioddata=pd, timeseries=finf_ts,
                                budget_filerecord="gwf_site.uzf.bud", wc_filerecord="gwf_site.uzf.wc", pname="uzf")
    flopy.mf6.ModflowGwfoc(gs, head_filerecord="gwf_site.hds", budget_filerecord="gwf_site.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.register_ims_package(imsf, ["gwf_reg", "gwf_site"])
    exd = lgr.get_exchange_data(angldegx=True, cdist=True)
    flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="gwf_reg", exgmnameb="gwf_site", nexg=len(exd), auxiliary=["ANGLDEGX", "CDIST"],
                            exchangedata=exd, filename="mar.gwfgwf")
    # ---------------- heat
    cnd = dict(alh=2.0, ath1=0.2, ath2=0.02, atv=0.02, ktw=0.58 * W, kts=2.5 * W)
    est = dict(porosity=0.30, heat_capacity_solid=840.0, density_solid=2650.0)
    er = flopy.mf6.ModflowGwe(sim, modelname="gwe_reg", save_flows=True)
    flopy.mf6.ModflowGwedis(er, **dreg)
    flopy.mf6.ModflowGweic(er, strt=T_BG)
    flopy.mf6.ModflowGweadv(er, scheme="upstream")
    flopy.mf6.ModflowGwecnd(er, **cnd)
    flopy.mf6.ModflowGweest(er, **est)
    flopy.mf6.ModflowGwessm(er, sources=[("west", "AUX", "TEMPERATURE"), ("river", "AUX", "TEMPERATURE"), ("rch", "AUX", "TEMPERATURE")])
    flopy.mf6.ModflowGweoc(er, temperature_filerecord="gwe_reg.ucn", budget_filerecord="gwe_reg.cbc", saverecord=[("TEMPERATURE", "ALL"), ("BUDGET", "ALL")])
    es = flopy.mf6.ModflowGwe(sim, modelname="gwe_site", save_flows=True)
    flopy.mf6.ModflowGwedis(es, **dsite)
    flopy.mf6.ModflowGweic(es, strt=T_BG)
    flopy.mf6.ModflowGweadv(es, scheme="upstream")
    flopy.mf6.ModflowGwecnd(es, **cnd)
    flopy.mf6.ModflowGweest(es, **est)
    flopy.mf6.ModflowGwessm(es, sources=[("rch", "AUX", "TEMPERATURE")])
    if basin:
        tts = {"filename": "gwe_site.uze.ts", "timeseries": ts_monthly(WATER_T, years), "time_series_namerecord": "water_t",
               "interpolation_methodrecord": "stepwise"}
        if uze_status == "constant":
            upd = {0: [[n, "status", "constant"] for n in range(len(bcells))] + [[n, "temperature", "water_t"] for n in range(len(bcells))]}
        else:
            upd = {0: [[n, "infiltration", "water_t"] for n in range(len(bcells))]}
        flopy.mf6.ModflowGweuze(es, flow_package_name="uzf", packagedata=[[n, T_BG] for n in range(len(bcells))], uzeperioddata=upd, timeseries=tts,
                                temperature_filerecord="gwe_site.uze.ucn", budget_filerecord="gwe_site.uze.bud", pname="uze")
    flopy.mf6.ModflowGweoc(es, temperature_filerecord="gwe_site.ucn", budget_filerecord="gwe_site.cbc", saverecord=[("TEMPERATURE", "ALL"), ("BUDGET", "ALL")])
    sim.register_ims_package(imse, ["gwe_reg", "gwe_site"])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf_reg", exgmnameb="gwe_reg", filename="reg.gwfgwe")
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf_site", exgmnameb="gwe_site", filename="site.gwfgwe")
    flopy.mf6.ModflowGwegwe(sim, exgtype="GWE6-GWE6", exgmnamea="gwe_reg", exgmnameb="gwe_site", gwfmodelname1="gwf_reg", gwfmodelname2="gwf_site",
                            nexg=len(exd), auxiliary=["ANGLDEGX", "CDIST"], exchangedata=exd, filename="mar.gwegwe")
    return sim, dict(bcells=bcells, nexg=len(exd))


def natural_state():
    ws = HERE / "_natural"
    if ws.exists():
        shutil.rmtree(ws)
    sim, info = build(ws, years=1, basin=False, transient=False, steps=1)
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, buf[-8:]
    hr = flopy.utils.HeadFile(ws / "gwf_reg.hds").get_data()
    hs = flopy.utils.HeadFile(ws / "gwf_site.hds").get_data()
    shutil.rmtree(ws, ignore_errors=True)
    print("natural water table under the basin: %.2f m; at MW-1: %.2f m" % (hs[0, 15, 15], hr[MW1]))
    return np.round(np.where(np.abs(hr) > 1e20, 20.0, hr), 4), np.round(hs, 4)


def main():
    hr, hs = natural_state()
    ws = OUT / "model"
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    sim, info = build(ws, strt_reg=hr, strt_site=hs)
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, buf[-8:]
    for p in ws.iterdir():
        if p.suffix in (".hds", ".cbc", ".ucn", ".grb", ".lst", ".bud", ".wc"):
            p.unlink()
    with open(OUT / "basin_operation.csv", "w") as f:
        f.write("month,water_temperature_C,permitted_flow_L_per_s,winter_only_flow_L_per_s\n")
        for m in range(12):
            f.write(f"{m + 1},{WATER_T[m]:.1f},{Q_PERMIT[m]:.0f},{Q_WINTER[m]:.0f}\n")
    size = sum(p.stat().st_size for p in OUT.rglob("*") if p.is_file())
    print("inputs written,", round(size / 1e6, 2), "MB; exchange connections", info["nexg"])


if __name__ == "__main__":
    main()
