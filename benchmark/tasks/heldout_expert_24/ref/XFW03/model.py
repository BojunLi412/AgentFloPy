"""XFW03 reference model: Loon Lake (LAK) with a weir outlet routed (MVR) to Loon Brook (SFR); 2025 drought season;
golf-course intake from the lake and town-well augmentation of the brook from Jun 1.  Feet / days.  Writes answer.json."""
import os, sys, json, csv, argparse, shutil, calendar
import numpy as np
import flopy

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XFW03"))
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
CFS = 86400.0
N, D = 40, 250.0
TOP, BOT1, BOT2, BOT3 = 1070.0, 1030.0, 1000.0, 940.0
WELL_XY = (7125.0, 4125.0)
AC_FT = 43560.0

CFG = dict(
    lak_conv="full",          # full: LAK LENGTH_CONVERSION 3.28081 + TIME_CONVERSION 86400 | time_only | none
    sfr_conv="full",          # same for SFR
    flip_gw_sign=False,       # trap: report the LAK 'lak' observation sign (+ = lake -> aquifer) as inflow
    mvr_relist=True,          # Aug-1 MVR block re-lists the lake-outlet -> brook mover
    ss_first=True,
    pan_coef=0.75,            # lake evaporation = 0.75 x pan
    weir_width_ft=3.66 * 3.28084,   # crest width given as 3.66 m
    nstp_per_day=1,           # daily time steps (0 -> one step per month)
    recharge_frac=0.20,
    newton=False,
    cell_div=1,
    ghb_w=1052.0, ghb_e=1043.0,
)


def read_inputs():
    rows = [l for l in open(os.path.join(INP, "lake_bottom_ft.txt")) if not l.startswith("#")]
    bot = np.array([[np.nan if v == "NaN" else float(v) for v in l.split()] for l in rows])
    clim = list(csv.DictReader(open(os.path.join(INP, "climate_2025.csv"))))
    return bot, clim


def build(ws, cfg):
    cfg = dict(CFG, **cfg)
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    lbot, clim = read_inputs()
    f = cfg["cell_div"]
    n, d = N * f, D / f
    lbot = np.kron(lbot, np.ones((f, f)))
    lake = ~np.isnan(lbot)
    bot1 = np.where(lake, lbot, BOT1)
    idom = np.ones((3, n, n), int)
    idom[0][lake] = 0
    # --- time: SS + 7 monthly periods (daily steps)
    mdays = [calendar.monthrange(2025, m)[1] for m in range(4, 11)]
    pdat = [(1.0, 1, 1.0)] + [(float(md), (md * cfg["nstp_per_day"]) if cfg["nstp_per_day"] else 1, 1.0) for md in mdays]
    sim = flopy.mf6.MFSimulation(sim_name="xfw03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(pdat), perioddata=pdat, time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=300, inner_maximum=300, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="xfw03", save_flows=True,
                               newtonoptions="newton under_relaxation" if cfg["newton"] else None)
    flopy.mf6.ModflowGwfdis(gwf, length_units="feet", nlay=3, nrow=n, ncol=n, delr=d, delc=d, top=TOP,
                            botm=[bot1, np.full((n, n), BOT2), np.full((n, n), BOT3)], idomain=idom)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=[60.0, 120.0, 0.5], k33=[6.0, 12.0, 0.05])
    flopy.mf6.ModflowGwfic(gwf, strt=1048.0)
    stokw = dict(steady_state={0: True}, transient={1: True}) if cfg["ss_first"] else dict(transient={1: True})
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], ss=1e-5, sy=[0.25, 0.20, 0.05], **stokw)
    ghb = []
    for i in range(n):
        for k, c in ((0, 1500.0), (1, 3000.0)):
            ghb.append(((k, i, 0), cfg["ghb_w"], c / f))
            ghb.append(((k, i, n - 1), cfg["ghb_e"], c / f))
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
    # --- climate (in/month -> ft/d), recharge = 20 % of precipitation on land; SS: annual averages
    p_ft = [float(c["precipitation_in"]) / 12.0 / md for c, md in zip(clim, mdays)]
    e_ft = [cfg["pan_coef"] * float(c["pan_evaporation_in"]) / 12.0 / md for c, md in zip(clim, mdays)]
    p_ss, e_ss = 38.0 / 12.0 / 365.25, 27.0 / 12.0 / 365.25
    rch = {0: cfg["recharge_frac"] * p_ss}
    for m in range(7):
        rch[m + 1] = cfg["recharge_frac"] * p_ft[m]
    flopy.mf6.ModflowGwfrcha(gwf, recharge=rch)
    # --- lake connections
    pk_conn = []
    for i in range(n):
        for j in range(n):
            if not lake[i, j]:
                continue
            pk_conn.append(((1, i, j), "vertical", 0.05, 0.0, 0.0, 0.0, 0.0))
            for di, dj in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                ii, jj = i + di, j + dj
                if 0 <= ii < n and 0 <= jj < n and not lake[ii, jj]:
                    pk_conn.append(((0, ii, jj), "horizontal", 0.05, 0.0, 0.0, d / 2.0, d))
    conn = [(0, k) + c for k, c in enumerate(pk_conn)]
    q_in = [float(c["loon_creek_inflow_cfs"]) * CFS for c in clim]
    lak_per = {0: [(0, "rainfall", p_ss), (0, "evaporation", e_ss), (0, "inflow", 2.0 * CFS), (0, "withdrawal", 0.0)]}
    for m in range(7):
        wd = 0.6 * CFS if 2 <= m <= 5 else 0.0          # golf-course intake Jun 1 - Sep 30
        lak_per[m + 1] = [(0, "rainfall", p_ft[m]), (0, "evaporation", e_ft[m]), (0, "inflow", q_in[m]),
                          (0, "withdrawal", wd)]
    conv = {"full": dict(length_conversion=3.28081, time_conversion=86400.0),
            "time_only": dict(time_conversion=86400.0), "none": {}}
    lakkw = conv[cfg["lak_conv"]]
    flopy.mf6.ModflowGwflak(gwf, mover=True, boundnames=True, nlakes=1, noutlets=1,
                            packagedata=[(0, 1048.0, len(conn), "loon")], connectiondata=conn,
                            outlets=[(0, 0, -1, "weir", 1047.5, cfg["weir_width_ft"], 0.0, 0.0)],
                            perioddata=lak_per, budget_filerecord="xfw03.lak.cbc",
                            observations={"xfw03.lak.csv": [("stage", "stage", 1), ("outq", "outlet", 1),
                                                            ("area", "surface-area", 1), ("gw", "lak", "loon")]},
                            **lakkw)
    # --- Loon Brook: from the cell east of the lake outlet, due east along row of the lake centre
    r0 = int((10000.0 - 5125.0) // d)
    c0 = int(np.max(np.where(lake[r0])[0])) + 1
    ncr = n - c0
    pk, cn = [], []
    for k in range(ncr):
        rtp = 1047.0 - 0.001 * d * (k + 0.5)
        pk.append((k, (0, r0, c0 + k), d, 10.0, 0.001, rtp, 1.0, 1.0, 0.035, 1 if k in (0, ncr - 1) else 2, 1.0, 0))
        c = [k]
        if k > 0:
            c.append(k - 1)
        if k < ncr - 1:
            c.append(-(k + 1))
        cn.append(c)
    gauge = 12 * f
    sfrkw = conv[cfg["sfr_conv"]]
    flopy.mf6.ModflowGwfsfr(gwf, mover=True, nreaches=ncr, packagedata=pk, connectiondata=cn,
                            perioddata=[(0, "inflow", 0.0)], budget_filerecord="xfw03.sfr.cbc",
                            observations={"xfw03.sfr.csv": [("gauge", "downstream-flow", gauge)]}, **sfrkw)
    # --- town well TW-1 (layer 2), 0.8 cfs all year; from Aug 1 its water goes to brook reach 6
    wr, wc = int((10000.0 - WELL_XY[1]) // d), int(WELL_XY[0] // d)
    flopy.mf6.ModflowGwfwel(gwf, mover=True, stress_period_data={0: [((1, wr, wc), -0.8 * CFS)]})
    lak_mv = ("lak_0", 0, "sfr_0", 0, "factor", 1.0)
    wel_mv = ("wel_0", 0, "sfr_0", 6 * f - 1, "factor", 1.0)
    jun = 3   # period index of June (0 = SS, 1 = Apr, 2 = May, 3 = Jun)
    mvr = {0: [lak_mv], jun: ([lak_mv, wel_mv] if cfg["mvr_relist"] else [wel_mv])}
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=2, maxpackages=3, packages=[("lak_0",), ("sfr_0",), ("wel_0",)],
                            perioddata=mvr, budget_filerecord="xfw03.mvr.cbc")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="xfw03.hds", budget_filerecord="xfw03.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "ALL")])
    return sim, gwf, dict(mdays=mdays, cfg=cfg)


def extract(ws, info):
    lo = np.atleast_1d(np.genfromtxt(os.path.join(ws, "xfw03.lak.csv"), delimiter=",", names=True))
    so = np.atleast_1d(np.genfromtxt(os.path.join(ws, "xfw03.sfr.csv"), delimiter=",", names=True))
    t = lo["time"] - 1.0                      # days after 2025-04-01 00:00 (SS period has length 1)
    outq = np.abs(lo["OUTQ"]) / CFS
    stage = lo["STAGE"]
    # cessation: first day (1 = Apr 1) whose end-of-day outlet discharge is < 0.05 cfs
    tr = t > 0
    day_end = t[tr]
    below = np.where(outq[tr] < 0.05)[0]
    cess = float(np.ceil(day_end[below[0]] - 1e-9)) if len(below) else float("nan")
    jun15 = 61.0 + 15.0                      # end of Jun 15 (Apr + May = 61 days)
    ig = int(np.argmin(np.abs(so["time"] - 1.0 - jun15)))
    gauge = abs(float(so["GAUGE"][ig])) / CFS
    # net groundwater inflow to the lake Jun 1 - Sep 30: LAK obs 'lak' (+ = lake -> aquifer, i.e. gain to GWF)
    dt = np.diff(np.concatenate([[0.0], lo["time"]]))
    sel = (t > 61.0 + 1e-9) & (t <= 183.0 + 1e-9)       # Jun 1 = day 62 -> t in (61, 183]
    vol = -float(np.sum(lo["GW"][sel] * dt[sel])) / AC_FT
    if info["cfg"]["flip_gw_sign"]:
        vol = -vol
    return {"lake_stage_oct31_ft": round(float(stage[-1]), 4), "outlet_cessation_day": cess,
            "brook_gauge_jun15_cfs": round(gauge, 4), "lake_net_gw_inflow_acft_jun_sep": round(vol, 2)}


def run(ws, cfg=None):
    sim, gwf, info = build(ws, cfg or {})
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise RuntimeError("\n".join(buff[-20:]))
    return extract(ws, info)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ws", default=os.path.join(HERE, "run"))
    ap.add_argument("--out", default=os.path.join(HERE, "answer.json"))
    a = ap.parse_args()
    ans = run(a.ws)
    json.dump(ans, open(a.out, "w"), indent=2)
    print(json.dumps(ans, indent=2))
