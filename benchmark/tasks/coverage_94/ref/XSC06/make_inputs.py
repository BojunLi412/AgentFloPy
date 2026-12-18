"""XSC06: writes the provided model (inputs/XSC06/model/) and wellfield.csv.

Coastal plain, metres and days, salt in kg/m3. GWF + BUY + GWT. 8 layers, 20 rows of 150 m, 55 columns (30 of 50 m at
the coast, 25 of 100 m inland), irregular shoreline (IDOMAIN). Sea = GHB on the first active column of every row;
inland inflow = GHB on the east edge of the lower aquifer; creek = SFR + SFT in row 10; tile drains (DRN) hand their
water to the creek through the mover (MVR / MVT); the town well pumps with a seasonal time series (TS).
The provided run is the forecast 2026-2045 without the new wellfield (20 stress periods of 365 d, 12 time steps each),
starting from a spun-up state (heads and concentrations written into the IC files).
Planted on purpose (existing_model_setting): the flow model has no storage package - flow is solved as a succession
of steady states, which is enough for the slow salt movement but not for the drawdown three months after the start of
a new wellfield, which the request asks for.
wellfield.csv has no pumping rate: the request does not give it either (needs_clarification task).
"""
import shutil, sys
from pathlib import Path
import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
OUT = HERE.parent.parent / "inputs" / "XSC06"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NLAY, NROW = 8, 20
DELR = np.array([50.0] * 30 + [100.0] * 25)
NCOL = len(DELR)
DELC = 150.0
TOP = 3.0
BOTM = [-5.0, -10.0, -15.0, -20.0, -25.0, -30.0, -35.0, -40.0]
CS = 35.0
ICREEK = 9                              # creek in row 10
TOWN = (5, 13, 34)                      # town well: layer 6, row 14, column 35
TOWN_Q = 1500.0                         # m3/d annual mean
FACT = [0.75, 0.75, 0.85, 0.95, 1.10, 1.30, 1.40, 1.35, 1.15, 0.95, 0.75, 0.70]
NEW = {"N1": (3, 30), "N2": (7, 30), "N3": (11, 30)}        # row, column (0-based); screened in layers 5 and 6
YEARS = 20
IMS_F = dict(outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-4, "strict"], outer_maximum=200, inner_maximum=500,
             linear_acceleration="bicgstab", complexity="moderate")
IMS_T = dict(outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-5, "strict"], outer_maximum=100, inner_maximum=500,
             linear_acceleration="bicgstab")


def shoreline():
    return [int(round(3.0 + 3.0 * np.sin(2.0 * np.pi * (i + 0.5) / NROW))) for i in range(NROW)]


def kfields():
    from scipy.ndimage import gaussian_filter
    rng = np.random.default_rng(606)
    k = np.zeros((NLAY, NROW, NCOL))
    fu = gaussian_filter(rng.standard_normal((NROW, NCOL)), 3.0, mode="reflect"); fu = (fu - fu.mean()) / fu.std()
    fl = gaussian_filter(rng.standard_normal((NROW, NCOL)), 4.0, mode="reflect"); fl = (fl - fl.mean()) / fl.std()
    k[0:3] = np.round(15.0 * np.exp(0.30 * fu), 2)
    k[3] = 0.5
    k[4:8] = np.round(50.0 * np.exp(0.25 * fl), 2)
    k33 = k / 10.0
    return k, k33


def build(ws, years=YEARS, strt=None, c0=None, steps=12, sto=False, town_const=False):
    ws = Path(ws)
    js = shoreline()
    k, k33 = kfields()
    xe = np.concatenate([[0.0], np.cumsum(DELR)])
    xc = 0.5 * (xe[:-1] + xe[1:])
    idomain = np.ones((NLAY, NROW, NCOL), dtype=int)
    for i in range(NROW):
        idomain[:, i, :js[i]] = 0
    sim = flopy.mf6.MFSimulation(sim_name="coast", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", start_date_time="2026-01-01", nper=years, perioddata=[(365.0, steps, 1.0)] * years)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", **IMS_F)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", **IMS_T)
    sim.register_ims_package(imsf, ["gwf"])
    sim.register_ims_package(imst, ["gwt"])
    dkw = dict(length_units="meters", nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC, top=TOP, botm=BOTM, idomain=idomain)
    flopy.mf6.ModflowGwfdis(gwf, **dkw)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0, 0, 0, 0, 0, 0], k=k, k33=k33, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=(strt if strt is not None else 1.0))
    if sto:
        flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0, 0, 0, 0, 0, 0], ss=1.0e-5, sy=0.18, transient={0: True})
    flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, nrhospecies=1, packagedata=[(0, 25.0 / CS, 0.0, "gwt", "CONCENTRATION")])
    sea = [[(l, i, js[i]), 0.0, 100.0, CS] for i in range(NROW) for l in range(NLAY)]
    flopy.mf6.ModflowGwfghb(gwf, auxiliary=["CONCENTRATION"], stress_period_data=sea, pname="sea")
    inl = [[(l, i, NCOL - 1), 2.6, 60.0, 0.0] for i in range(NROW) for l in range(4, 8)]
    flopy.mf6.ModflowGwfghb(gwf, auxiliary=["CONCENTRATION"], stress_period_data=inl, pname="inland")
    flopy.mf6.ModflowGwfrcha(gwf, recharge=250.0 / 1000.0 / 365.0, pname="rch")
    # town well with a seasonal time series (monthly values, stepwise)
    month = 365.0 / 12.0
    if town_const:
        flopy.mf6.ModflowGwfwel(gwf, boundnames=True, stress_period_data=[[TOWN, -TOWN_Q, "town"]], pname="wells")
    else:
        tsd = [(m * month, -TOWN_Q * FACT[m % 12]) for m in range(12 * years)] + [(12 * years * month, -TOWN_Q * FACT[0])]
        flopy.mf6.ModflowGwfwel(gwf, boundnames=True, stress_period_data=[[TOWN, "town_q", "town"]],
                                timeseries={"filename": "gwf.wel.ts", "timeseries": tsd, "time_series_namerecord": "town_q",
                                            "interpolation_methodrecord": "stepwise"}, pname="wells")
    # creek: row 10 from the inland edge to the shoreline
    cols = list(range(NCOL - 1, js[ICREEK] - 1, -1))
    dist = np.concatenate([[0.0], np.cumsum(DELR[cols])])
    total = dist[-1]
    pk, cn = [], []
    for n, j in enumerate(cols):
        mid = 0.5 * (dist[n] + dist[n + 1])
        rtp = 2.0 - 2.3 * mid / total
        pk.append([n, (0, ICREEK, j), DELR[j], 4.0, 2.3 / total, round(rtp, 4), 0.5, 0.5, 0.035, 1 if n in (0, len(cols) - 1) else 2, 1.0, 0])
        c = [n]
        if n > 0:
            c.append(n - 1)
        if n < len(cols) - 1:
            c.append(-(n + 1))
        cn.append(c)
    flopy.mf6.ModflowGwfsfr(gwf, time_conversion=86400.0, length_conversion=1.0, mover=True, nreaches=len(cols), packagedata=pk,
                            connectiondata=cn, perioddata={0: [[0, "inflow", 800.0]]}, budget_filerecord="gwf.sfr.bud", pname="creek")
    # tile drains north of the creek, discharging to the creek reach in the same column
    dcells = [(0, i, j) for i in range(2, 8) for j in range(8, 21)]
    flopy.mf6.ModflowGwfdrn(gwf, mover=True, stress_period_data=[[c, 0.35, 30.0] for c in dcells], pname="drains")
    reach_of_col = {j: n for n, j in enumerate(cols)}
    mvr = [["drains", n, "creek", reach_of_col[c[2]], "FACTOR", 1.0] for n, c in enumerate(dcells)]
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=len(mvr), maxpackages=2, packages=[["drains"], ["creek"]], perioddata={0: mvr})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc", saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    # transport
    flopy.mf6.ModflowGwtdis(gwt, **dkw)
    flopy.mf6.ModflowGwtic(gwt, strt=(c0 if c0 is not None else 0.0))
    flopy.mf6.ModflowGwtadv(gwt, scheme="upstream")
    flopy.mf6.ModflowGwtdsp(gwt, alh=10.0, ath1=1.0, ath2=0.1, atv=0.1, diffc=8.64e-5)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.30)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("sea", "AUX", "CONCENTRATION"), ("inland", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtsft(gwt, flow_package_name="creek", packagedata=[[n, 0.2] for n in range(len(cols))],
                            reachperioddata={0: [[0, "inflow", 0.2]]}, concentration_filerecord="gwt.sft.ucn",
                            budget_filerecord="gwt.sft.bud", pname="creek_sft")
    flopy.mf6.ModflowGwtmvt(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    return sim, dict(js=js, xc=xc, cols=cols, dcells=dcells, idomain=idomain)


def spin_up(years=250):
    ws = HERE / "_spinup"
    if ws.exists():
        shutil.rmtree(ws)
    sim, info = build(ws, years=years, town_const=True, steps=6)
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, buf[-8:]
    hf = flopy.utils.HeadFile(ws / "gwf.hds"); h = hf.get_data(totim=hf.get_times()[-1]); hf.close()
    uf = flopy.utils.HeadFile(ws / "gwt.ucn", text="CONCENTRATION")
    tt = uf.get_times()
    c = uf.get_data(totim=tt[-1])
    xc = info["xc"]
    for t in (tt[49], tt[99], tt[149], tt[199], tt[-1]):
        cb = uf.get_data(totim=t)[-1, 7, :]
        j = np.where((cb[:-1] >= 17.5) & (cb[1:] < 17.5) & (cb[:-1] < 1e20))[0]
        print("  year", round(t / 365), "toe row 8, bottom layer:", round(float(xc[j[-1]] + (cb[j[-1]] - 17.5) / (cb[j[-1]] - cb[j[-1] + 1]) * (xc[j[-1] + 1] - xc[j[-1]])), 1) if len(j) else None)
    uf.close()
    shutil.rmtree(ws, ignore_errors=True)
    h = np.where(np.abs(h) > 1e20, 0.0, h)
    c = np.where(np.abs(c) > 1e20, 0.0, c)
    return np.round(h, 4), np.round(np.clip(c, 0.0, CS), 4)


def main():
    h, c = spin_up()
    ws = OUT / "model"
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    sim, info = build(ws, strt=h, c0=c)
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, buf[-8:]
    for p in ws.iterdir():
        if p.suffix in (".hds", ".cbc", ".ucn", ".grb", ".lst", ".bud"):
            p.unlink()
    xe = np.concatenate([[0.0], np.cumsum(DELR)])
    with open(OUT / "wellfield.csv", "w") as f:
        f.write("well,row,column,x_m,y_m,screen_top_layer,screen_bottom_layer,start_date\n")
        for nm, (i, j) in NEW.items():
            f.write(f"{nm},{i + 1},{j + 1},{0.5 * (xe[j] + xe[j + 1]):.0f},{(NROW - i - 0.5) * DELC:.0f},5,6,2028-01-01\n")
    size = sum(p.stat().st_size for p in OUT.rglob("*") if p.is_file())
    print("inputs written,", round(size / 1e6, 2), "MB; shoreline columns", info["js"], "creek reaches", len(info["cols"]))


if __name__ == "__main__":
    main()
