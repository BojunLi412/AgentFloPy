"""XSC05: writes the provided model (inputs/XSC05/model/), the four drought recharge arrays and drought_climate.csv.

Cinder Lake basin, feet and days, 2 layers, 36 rows x 30 columns of 600 ft cells, irregular basin outline (IDOMAIN).
GWF + GWT (TDS in mg/L). Creek (SFR) with an irrigation diversion (UPTO 3 cfs in the 2nd and 3rd quarter) feeds the
lake (LAK) through the mover; the lake outlet feeds the outlet stream (SFR) through the mover; SFT, LKT and MVT carry
the dissolved solids. Recharge is a time-array series of quarterly arrays (RCHA + TAS). The provided run is the
"average climate" forecast 2025-2029 (20 quarters of 91.25 d, 3 time steps each); its starting heads, lake stage and
concentrations come from a spin-up made here.
The lake outlet of the provided model is a SPECIFIED release (the gated culvert that was removed in 2024, set to the
mean spill of the spin-up); the request says so and asks for the rock sill (weir, crest 4196.0 ft, 8 ft wide).
Planted on purpose (existing_model_setting, not mentioned in the request): the irrigation diversion is entered with
priority FRACTION (a fraction of the creek flow, tuned so that the average year gives the 3 cfs of the water right)
instead of UPTO 3 cfs. In the average year both give the same diversion; in a drought the fraction takes too little.
"""
import shutil
from pathlib import Path
import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
OUT = HERE.parent.parent / "inputs" / "XSC05"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NLAY, NROW, NCOL, D = 2, 36, 30, 600.0
CFS = 86400.0                      # 1 cfs in ft3/d
QTR = 91.25
NQ = 20
BOT1, BOT2 = 4120.0, 4020.0
LAKE_C = (8700.0, 7500.0)          # x from the west edge, y from the south edge (ft)
LAKE_AX = (2750.0, 2150.0)
SILL, SILL_W = 4196.0, 8.0
INFLOW_CFS = [5.0, 12.0, 3.0, 4.0]            # creek inflow by quarter, average year
DIV_CFS = [0.0, 3.0, 3.0, 0.0]                 # diversion right by quarter
RAIN_IN = [4.0, 4.5, 1.5, 4.0]                 # lake rainfall, inches per quarter (14 in/yr)
EVAP_IN = [5.0, 15.0, 20.0, 8.0]               # lake evaporation, inches per quarter (48 in/yr)
SPILL_CFS = 1.3
TDS_CREEK, TDS_LAKE0 = 180.0, 1500.0
JCREEK = 14                                     # creek and outlet stream in column 15


def geometry():
    xc = (np.arange(NCOL) + 0.5) * D
    yc = (NROW - np.arange(NROW) - 0.5) * D                     # northing of the row centres
    X, Y = np.meshgrid(xc, yc)
    # basin outline: ellipse around the centre of the grid; cells outside are bedrock (inactive)
    active = ((X - 9000.0) / 9400.0) ** 2 + ((Y - 10800.0) / 11300.0) ** 2 <= 1.0
    rho2 = ((X - LAKE_C[0]) / LAKE_AX[0]) ** 2 + ((Y - LAKE_C[1]) / LAKE_AX[1]) ** 2
    lake = rho2 <= 1.0
    dist = np.hypot(X - LAKE_C[0], Y - LAKE_C[1])
    top = 4199.5 + 0.0011 * dist + 0.0012 * np.clip(Y - LAKE_C[1], 0.0, None)
    top = np.where(lake, 4178.0 + 16.0 * rho2, top)            # lake bed: 4178 ft in the middle, 4194 ft at the shore
    return X, Y, active, lake, np.round(top, 2)


def fields():
    from scipy.ndimage import gaussian_filter
    rng = np.random.default_rng(505)
    f1 = gaussian_filter(rng.standard_normal((NROW, NCOL)), 3.0, mode="reflect"); f1 = (f1 - f1.mean()) / f1.std()
    f2 = gaussian_filter(rng.standard_normal((NROW, NCOL)), 4.0, mode="reflect"); f2 = (f2 - f2.mean()) / f2.std()
    k1 = np.round(30.0 * np.exp(0.45 * f1), 2)
    k2 = np.round(8.0 * np.exp(0.30 * f2), 2)
    return k1, k2


def recharge_arrays(X, Y, active, lake, drought=False):
    """quarterly recharge in inches per quarter: valley floor, irrigated fields (quarters 2 and 3), mountain front."""
    front = active & (~np.roll(active, 1, axis=0) | ~np.roll(active, 1, axis=1) | ~np.roll(active, -1, axis=1)) & (Y > 12000.0)
    fields_ = active & (X > 3000.0) & (X < 7800.0) & (Y > 11400.0) & (Y < 16200.0)
    out = []
    for q in range(4):
        a = np.full((NROW, NCOL), [0.30, 0.25, 0.05, 0.20][q])
        a[fields_] += [0.0, 1.6, 2.2, 0.0][q]
        a[front] += [3.5, 5.0, 1.0, 2.0][q]
        if drought:
            # the gridded drought product knows neither the basin outline nor the lake: values everywhere
            a = a * [0.45, 0.40, 0.50, 0.45][q]
            a[fields_] += [0.0, 0.5, 0.7, 0.0][q]              # irrigation return flow persists
        else:
            a[~active] = 0.0
            a[lake] = 0.0
        out.append(np.round(a, 3))
    return out, front, fields_


def build(ws, outlet="specified", strt=None, lake_stage=4196.6, c0=None, lake_c0=TDS_LAKE0, nq=NQ, run_gwt=True,
          div_fraction=None, spill_cfs=SPILL_CFS):
    X, Y, active, lake, top = geometry()
    k1, k2 = fields()
    rch_q, front, fields_ = recharge_arrays(X, Y, active, lake)
    ws = Path(ws)
    sim = flopy.mf6.MFSimulation(sim_name="cinder", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", start_date_time="2025-01-01", nper=nq, perioddata=[(QTR, 3, 1.0)] * nq)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-7,
                                rcloserecord=[1e-2, "strict"], outer_maximum=200, inner_maximum=300, linear_acceleration="bicgstab")
    sim.register_ims_package(imsf, ["gwf"])
    idomain = np.stack([active, active]).astype(int)
    flopy.mf6.ModflowGwfdis(gwf, length_units="feet", nlay=NLAY, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=top,
                            botm=np.stack([np.full((NROW, NCOL), BOT1), np.full((NROW, NCOL), BOT2)]), idomain=idomain)
    k = np.stack([k1, k2])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=k, k33=k / 10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=(strt if strt is not None else 4200.0))
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0], ss=2.0e-6, sy=0.15, transient={0: True})
    # underflow out of the basin: GHB in layer 2 on the southern rim
    ghb = [[(1, i, j), 4183.0, 400.0, 0.0] for i in range(NROW) for j in range(NCOL)
           if active[i, j] and i >= 30 and (i == NROW - 1 or not active[i + 1, j])]
    flopy.mf6.ModflowGwfghb(gwf, auxiliary=["CONCENTRATION"], stress_period_data=ghb, pname="underflow")
    # recharge: quarterly arrays (ft/d) in a time-array series, TDS as auxiliary array
    tas = {q * QTR: rch_q[q % 4] / 12.0 / QTR for q in range(nq)}
    tas[nq * QTR] = rch_q[0] / 12.0 / QTR
    crch = np.where(fields_, 1200.0, np.where(front, 150.0, 500.0)) * active
    rch = flopy.mf6.ModflowGwfrcha(gwf, auxiliary=["CONCENTRATION"], recharge="TIMEARRAYSERIES rch_qtr", aux=[crch], pname="rch")
    rch.tas.initialize(filename="gwf.rch.tas", tas_array=tas, time_series_namerecord="rch_qtr", interpolation_methodrecord="stepwise")
    # ---- stream: creek (column 15, from the north edge to the lake), canal stub, outlet stream (lake to the south edge)
    rows_c = [i for i in range(NROW) if active[i, JCREEK] and not lake[i, JCREEK]]
    north = [i for i in rows_c if i < min(np.where(lake[:, JCREEK])[0])]
    south = [i for i in rows_c if i > max(np.where(lake[:, JCREEK])[0])]
    pk, cn = [], []
    nrch_c = len(north)
    idiv = 5                                           # diversion from creek reach 6
    for n, i in enumerate(north):
        rtp = top[i, JCREEK] - 3.0
        slope = 0.0023 if n < nrch_c - 1 else 0.0015
        pk.append([n, (0, i, JCREEK), D, 8.0, slope, rtp, 1.0, 0.25, 0.035, None, 1.0, 1 if n == idiv else 0, "creek"])
    canal = nrch_c
    i_c = north[idiv]
    pk.append([canal, (0, i_c, JCREEK - 1), D, 10.0, 0.001, top[i_c, JCREEK - 1] - 2.0, 1.0, 0.0, 0.03, None, 0.0, 0, "canal"])
    first_out = nrch_c + 1
    for n, i in enumerate(south):
        rtp = min(top[i, JCREEK] - 3.0, 4194.5 - 0.6 * n)
        pk.append([first_out + n, (0, i, JCREEK), D, 8.0, 0.001, rtp, 1.0, 0.25, 0.035, None, 1.0, 0, "outlet_stream"])
    nreach = len(pk)
    for n in range(nreach):
        c = [n]
        if n < nrch_c:
            if n > 0:
                c.append(n - 1)
            if n < nrch_c - 1:
                c.append(-(n + 1))
            if n == idiv:
                c.append(-canal)
        elif n == canal:
            c.append(idiv)
        else:
            if n > first_out:
                c.append(n - 1)
            if n < nreach - 1:
                c.append(-(n + 1))
        cn.append(c)
        pk[n][9] = len(c) - 1
    div = [[idiv, 0, canal, "UPTO" if div_fraction is None else "FRACTION"]]
    sfr_pd = {}
    for q in range(nq):
        dv = DIV_CFS[q % 4] * CFS if div_fraction is None else div_fraction[q % 4]
        sfr_pd[q] = [[0, "inflow", INFLOW_CFS[q % 4] * CFS], [idiv, "diversion", 0, dv]]
    flopy.mf6.ModflowGwfsfr(gwf, length_conversion=3.28081, time_conversion=86400.0, boundnames=True, mover=True,
                            nreaches=nreach, packagedata=pk, connectiondata=cn, diversions=div, perioddata=sfr_pd,
                            budget_filerecord="gwf.sfr.bud", stage_filerecord="gwf.sfr.stg", pname="sfr")
    # ---- lake on top of layer 1 (vertical connections, bed = cell top)
    lcells = [(i, j) for i in range(NROW) for j in range(NCOL) if lake[i, j]]
    conn = [[0, n, (0, i, j), "VERTICAL", 0.01, 0.0, 0.0, 0.0, 0.0] for n, (i, j) in enumerate(lcells)]
    lpk = [[0, lake_stage, len(conn), "cinder_lake"]]
    if outlet == "specified":
        outlets = [[0, 0, -1, "SPECIFIED", 0.0, 0.0, 0.0, 0.0]]
        lkw = {}
    else:
        outlets = [[0, 0, -1, "WEIR", SILL, SILL_W, 0.0, 0.0]]
        lkw = dict(length_conversion=3.28081, time_conversion=86400.0)
    lak_pd = {}
    for q in range(nq):
        lak_pd[q] = [[0, "rainfall", RAIN_IN[q % 4] / 12.0 / QTR], [0, "evaporation", EVAP_IN[q % 4] / 12.0 / QTR]]
        if outlet == "specified" and q == 0:
            lak_pd[q].append([0, "rate", -round(spill_cfs * CFS, 0)])
    flopy.mf6.ModflowGwflak(gwf, boundnames=True, mover=True, nlakes=1, noutlets=1, packagedata=lpk, connectiondata=conn,
                            outlets=outlets, perioddata=lak_pd, budget_filerecord="gwf.lak.bud", stage_filerecord="gwf.lak.stg",
                            pname="lak", **lkw)
    mvr = [["sfr", nrch_c - 1, "lak", 0, "FACTOR", 1.0], ["lak", 0, "sfr", first_out, "FACTOR", 1.0]]
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=2, maxpackages=2, packages=[["sfr"], ["lak"]], perioddata={0: mvr},
                            budget_filerecord="gwf.mvr.bud")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    info = dict(active=active, lake=lake, top=top, lcells=lcells, nrch_c=nrch_c, canal=canal, first_out=first_out, nreach=nreach, idiv=idiv,
                front=front, fields=fields_, X=X, Y=Y)
    if not run_gwt:
        return sim, info
    # ---- transport of dissolved solids (mg/L)
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-2, "strict"],
                                outer_maximum=100, inner_maximum=300, linear_acceleration="bicgstab")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, length_units="feet", nlay=NLAY, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=top,
                            botm=np.stack([np.full((NROW, NCOL), BOT1), np.full((NROW, NCOL), BOT2)]), idomain=idomain)
    if c0 is None:
        base = 500.0 + 1500.0 * np.exp(-((X - LAKE_C[0]) ** 2 + (Y - LAKE_C[1] + 1500.0) ** 2) / 5000.0 ** 2)
        c0 = np.round(np.stack([base, base * 1.3]), 1)
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="upstream")
    flopy.mf6.ModflowGwtdsp(gwt, alh=100.0, ath1=10.0, atv=1.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("rch", "AUX", "CONCENTRATION"), ("underflow", "AUX", "CONCENTRATION")])
    sft_pk = [[n, 180.0 if n < first_out else lake_c0] for n in range(nreach)]
    flopy.mf6.ModflowGwtsft(gwt, flow_package_name="sfr", packagedata=sft_pk, reachperioddata={0: [[0, "inflow", TDS_CREEK]]},
                            concentration_filerecord="gwt.sft.ucn", budget_filerecord="gwt.sft.bud", pname="sft")
    flopy.mf6.ModflowGwtlkt(gwt, flow_package_name="lak", packagedata=[[0, lake_c0]], concentration_filerecord="gwt.lkt.ucn",
                            budget_filerecord="gwt.lkt.bud", pname="lkt")
    flopy.mf6.ModflowGwtmvt(gwt, budget_filerecord="gwt.mvt.bud")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    return sim, info


def spin_up():
    """40 average years with the weir outlet: heads, lake stage, groundwater and lake TDS of a 1 January."""
    ws = HERE / "_spinup"
    if ws.exists():
        shutil.rmtree(ws)
    sim, info = build(ws, outlet="weir", nq=160)
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, buf[-8:]
    hf = flopy.utils.HeadFile(ws / "gwf.hds")
    h = hf.get_data(totim=hf.get_times()[-1]); hf.close()
    sf = flopy.utils.HeadFile(ws / "gwf.lak.stg", text="STAGE")
    st = sf.get_alldata()[:, 0, 0, 0]; sf.close()
    uf = flopy.utils.HeadFile(ws / "gwt.ucn", text="CONCENTRATION")
    c = uf.get_data(totim=uf.get_times()[-1]); uf.close()
    lf = flopy.utils.HeadFile(ws / "gwt.lkt.ucn", text="CONCENTRATION")
    cl = lf.get_alldata()[:, 0, 0, 0]; lf.close()
    sb = flopy.utils.CellBudgetFile(ws / "gwf.sfr.bud", precision="double")
    lb = flopy.utils.CellBudgetFile(ws / "gwf.lak.bud", precision="double")
    tt = sb.get_times()[-12:]
    # flow arriving at the diversion reach (inflow from the reach above) and the diversion, last spin-up year
    fja = [sb.get_data(text="FLOW-JA-FACE", totim=t)[0] for t in tt]
    up = np.array([float(f["q"][(f["node"] == info["idiv"] + 1) & (f["node2"] == info["idiv"])].sum()) for f in fja])
    dv = np.array([float(-f["q"][(f["node"] == info["idiv"] + 1) & (f["node2"] == info["canal"] + 1)].sum()) for f in fja])
    spill = float(np.mean([-lb.get_data(text="TO-MVR", totim=t)[0]["q"].sum() for t in tt]) / CFS)
    sb.close(); lb.close()
    frac = [0.0, round(float(dv[3:6].mean() / up[3:6].mean()), 4), 1.0, 0.0]
    print("flow reaching the diversion reach by month (cfs):", np.round(up / CFS, 3))
    print("diverted by month (cfs):", np.round(dv / CFS, 3), "-> fractions by quarter", frac, "; mean spill (cfs)", round(spill, 3))
    shutil.rmtree(ws, ignore_errors=True)
    print("spin-up lake stage, last 8 steps:", np.round(st[-8:], 3), "stage one year earlier:", round(float(st[-13]), 3))
    print("spin-up lake TDS, last 5 years (year end):", np.round(cl[-49::12], 1))
    return (np.round(np.where(h > 1e20, 4200.0, h), 3), round(float(st[-1]), 3), np.round(np.where(c > 1e20, 0.0, c), 1),
            round(float(cl[-1]), 1), frac, round(spill, 2))


def main():
    strt, stage, c0, clake, frac, spill = spin_up()
    ws = OUT / "model"
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    sim, info = build(ws, outlet="specified", strt=strt, lake_stage=stage, c0=c0, lake_c0=clake, div_fraction=frac, spill_cfs=spill)
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, buf[-8:]
    for p in ws.iterdir():
        if p.suffix in (".hds", ".cbc", ".ucn", ".grb", ".lst", ".bud", ".stg"):
            p.unlink()
    # drought data
    X, Y, active, lake, top = geometry()
    dq, _, _ = recharge_arrays(X, Y, active, lake, drought=True)
    for q in range(4):
        np.savetxt(OUT / f"drought_recharge_q{q + 1}.txt", dq[q], fmt="%.3f",
                   header=f"drought recharge, quarter {q + 1}, inches per quarter; 36 rows (north to south) x 30 columns (west to east)")
    with open(OUT / "drought_climate.csv", "w") as f:
        f.write("quarter,creek_inflow_cfs,creek_tds_mg_per_L,lake_rainfall_in_per_quarter,lake_evaporation_in_per_quarter\n")
        for q in range(4):
            f.write(f"{q + 1},{INFLOW_CFS[q] * 0.45:.2f},{[260, 240, 420, 300][q]},{RAIN_IN[q] * 0.5:.2f},{EVAP_IN[q] * 1.15:.2f}\n")
    size = sum(p.stat().st_size for p in OUT.rglob("*") if p.is_file())
    print("inputs written,", round(size / 1e6, 2), "MB; lake cells", len(info["lcells"]), "active cells per layer", int(info["active"].sum()),
          "creek reaches", info["nrch_c"], "outlet reaches", info["nreach"] - info["first_out"], "start stage", stage)


if __name__ == "__main__":
    main()
