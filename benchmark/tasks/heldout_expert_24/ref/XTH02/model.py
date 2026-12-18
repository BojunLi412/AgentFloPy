"""XTH02 reference: Las Garzas block 7 tile-drain salinity (GWF + GWT, monthly, 2026-2045).

Run:  python model.py            -> writes answer.json next to this file
`build_run(ws, v)` takes a dict of variant switches used by traps/ and verify.py.
"""
from __future__ import annotations

import calendar
import csv
import json
import os
import shutil
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "XTH02"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

LX, LY = 2000.0, 1200.0
TOP = 100.0
BOTM = [96.0, 88.0, 75.0, 60.0]
KH = [0.5, 8.0, 25.0, 12.0]
KV = [0.05, 0.8, 2.5, 1.2]
SY = [0.08, 0.2, 0.2, 0.2]
SS = [1e-5, 5e-6, 5e-6, 5e-6]
POR = [0.40, 0.33, 0.30, 0.32]
C0 = [1400.0, 1100.0, 900.0, 1500.0]
GHBW = {"head": 99.8, "cond_per_m": [0.0, 0.06, 0.18, 0.10], "tds": 900.0}
GHBE = {"head": 97.6, "cond_per_m": [0.04, 0.12, 0.40, 0.20], "tds": 1500.0}
GHBB = {"head": 99.4, "leakance": 5.0e-5, "tds": 8000.0}
RIV = {"stage": 99.6, "rbot": 98.6, "cond_per_m": 0.10}
DRN = {"coef_per_d": 0.01}
EVT = {"surf": 100.0, "exdp": 2.5}
RAIN_TDS = 20.0
DP_IRR, DP_RAIN = 0.22, 0.15
SS_PERIOD = {"rch_mm_d": 0.63, "et_mm_d": 0.97, "rch_tds": 1600.0, "canal_tds": 450.0}
DISP = {"alh": 10.0, "ath1": 1.0, "ath2": 0.01, "atv": 0.01}

KEYS = ["drain_tds_2045_mg_per_L", "drain_salt_2045_tonnes", "salt_storage_gain_2026_2045_tonnes",
        "mw3_tds_end2045_mg_per_L"]


def read_inputs(fix_canal_units: bool = True) -> dict:
    w = list(csv.DictReader(open(INP / "monthly_water_2026_2045.csv")))
    c = {r["month"]: float(r["canal_TDS_mg_L"]) for r in csv.DictReader(open(INP / "canal_tds_2026_2045.csv"))}
    months = [r["month"] for r in w]
    irr = np.array([float(r["irrigation_applied_mm"]) for r in w])
    rain = np.array([float(r["rainfall_mm"]) for r in w])
    etm = np.array([float(r["gw_et_max_mm_per_day"]) for r in w])
    ctds = np.array([c[m] for m in months])
    if fix_canal_units:
        ctds = ctds * 1000.0          # the file holds g/L under a mg/L label (0.37-0.56 'mg/L' is impossible)
    ndays = np.array([calendar.monthrange(int(m[:4]), int(m[5:]))[1] for m in months], dtype=float)
    gj = json.load(open(INP / "field_features.geojson"))
    return dict(months=months, irr=irr, rain=rain, etm=etm, ctds=ctds, ndays=ndays, gj=gj)


def line_cells(x0, x1, y, delr, delc, nrow, ncol):
    """cells crossed by the horizontal line y=const between x0 and x1 -> (row, col, length)."""
    row = int((LY - y) // delc)
    out = []
    for j in range(ncol):
        L = max(0.0, min(x1, (j + 1) * delr) - max(x0, j * delr))
        if L > 1e-9:
            out.append((row, j, L))
    return out


def stresses(d: dict, v: dict):
    dp_mm = DP_IRR * d["irr"] + DP_RAIN * d["rain"]
    rch = dp_mm / 1000.0 / d["ndays"]                         # m/d
    crch = (d["irr"] * d["ctds"] + d["rain"] * RAIN_TDS) / dp_mm
    if v.get("rch_tds_equals_canal"):
        crch = d["ctds"].copy()
    et = d["etm"] / 1000.0
    if v.get("annual_mean_stresses"):
        for y in range(len(rch) // 12):
            s = slice(12 * y, 12 * y + 12)
            w = d["ndays"][s]
            rm = np.sum(rch[s] * w) / np.sum(w)
            cm = np.sum(rch[s] * w * crch[s]) / np.sum(rch[s] * w)
            rch[s], crch[s], et[s] = rm, cm, np.sum(et[s] * w) / np.sum(w)
    return rch, crch, et


def build_run(ws: str | os.PathLike, v: dict | None = None) -> dict:
    v = dict(v or {})
    d = read_inputs(fix_canal_units=not v.get("canal_g_per_L_uncorrected", False))
    cell = v.get("cell", 50.0)
    nsub = v.get("nstp", 1)
    ncol, nrow, nlay = int(round(LX / cell)), int(round(LY / cell)), 4
    delr = delc = cell
    ws = Path(ws)
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    nm = len(d["months"])
    rch, crch, et = stresses(d, v)

    sim = flopy.mf6.MFSimulation(sim_name="lg7", sim_ws=str(ws), exe_name=MF6)
    pd = [(1.0, 1, 1.0)] + [(float(nd), nsub, 1.0) for nd in d["ndays"]]
    flopy.mf6.ModflowTdis(sim, nper=len(pd), perioddata=pd, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=200, inner_maximum=300, linear_acceleration="bicgstab")
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=TOP, botm=BOTM)
    kv = list(KV)
    if "kv1" in v:
        kv[0] = v["kv1"]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0, 0], k=KH, k33=kv, save_specific_discharge=True,
                            save_saturation=True)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0, 0], sy=SY, ss=SS, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfic(gwf, strt=98.8)

    rch_spd = {0: SS_PERIOD["rch_mm_d"] / 1000.0}
    rch_aux = {0: [SS_PERIOD["rch_tds"]]}
    evt_rate = {0: SS_PERIOD["et_mm_d"] / 1000.0}
    for k in range(nm):
        rch_spd[k + 1] = float(rch[k])
        rch_aux[k + 1] = [float(crch[k])]
        evt_rate[k + 1] = float(et[k])
    flopy.mf6.ModflowGwfrcha(gwf, pname="RCH-1", recharge=rch_spd, auxiliary=["TDS"], aux=rch_aux)
    flopy.mf6.ModflowGwfevta(gwf, pname="EVT-1", surface=EVT["surf"], rate=evt_rate, depth=EVT["exdp"],
                             auxiliary=["TDS"], aux={0: [0.0]})

    feats = d["gj"]["features"]
    canal = [f for f in feats if f["properties"]["kind"] == "canal"][0]
    (xa, ya), (xb, yb) = canal["geometry"]["coordinates"]
    rcells = line_cells(min(xa, xb), max(xa, xb), ya, delr, delc, nrow, ncol)
    cpm = v.get("riv_cond_per_m", RIV["cond_per_m"])
    riv_spd = {0: [((0, r, c), RIV["stage"], cpm * L, RIV["rbot"], SS_PERIOD["canal_tds"]) for r, c, L in rcells]}
    for k in range(nm):
        riv_spd[k + 1] = [((0, r, c), RIV["stage"], cpm * L, RIV["rbot"], float(d["ctds"][k])) for r, c, L in rcells]
    flopy.mf6.ModflowGwfriv(gwf, pname="RIV-1", stress_period_data=riv_spd, auxiliary=["TDS"])

    poly = [f for f in feats if f["properties"]["kind"] == "tile_drained_area"][0]
    pv = np.array(poly["geometry"]["coordinates"][0])
    zdr = poly["properties"]["drain_elev_m"]
    path = __import__("matplotlib.path", fromlist=["Path"]).Path(pv)
    xc = (np.arange(ncol) + 0.5) * delr
    yc = LY - (np.arange(nrow) + 0.5) * delc
    XC, YC = np.meshgrid(xc, yc)
    inside = path.contains_points(np.c_[XC.ravel(), YC.ravel()]).reshape(nrow, ncol)
    drn = [((0, i, j), zdr, DRN["coef_per_d"] * delr * delc) for i in range(nrow) for j in range(ncol) if inside[i, j]]
    flopy.mf6.ModflowGwfdrn(gwf, pname="DRN-1", stress_period_data={0: drn})

    ghb_w = [((k, i, 0), GHBW["head"], GHBW["cond_per_m"][k] * delc, GHBW["tds"]) for k in range(1, 4) for i in range(nrow)]
    ghb_e = [((k, i, ncol - 1), GHBE["head"], GHBE["cond_per_m"][k] * delc, GHBE["tds"]) for k in range(4) for i in range(nrow)]
    ghb_b = [((3, i, j), GHBB["head"], GHBB["leakance"] * delr * delc, GHBB["tds"]) for i in range(nrow) for j in range(ncol)]
    flopy.mf6.ModflowGwfghb(gwf, pname="GHB-W", filename="gwf.ghbw", stress_period_data={0: ghb_w}, auxiliary=["TDS"])
    flopy.mf6.ModflowGwfghb(gwf, pname="GHB-E", filename="gwf.ghbe", stress_period_data={0: ghb_e}, auxiliary=["TDS"])
    flopy.mf6.ModflowGwfghb(gwf, pname="GHB-B", filename="gwf.ghbb", stress_period_data={0: ghb_b}, auxiliary=["TDS"])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="bicgstab", outer_dvclose=1e-6,
                                inner_dvclose=1e-8, rcloserecord=[1e-6, "strict"], outer_maximum=100, inner_maximum=300)
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    flopy.mf6.ModflowGwtadv(gwt, scheme=v.get("scheme", "tvd"))
    dsp = dict(DISP)
    if v.get("atv_only"):
        dsp.pop("ath2")                    # ATH2 then defaults to ATH1
    if not v.get("xt3d_on"):
        dsp["xt3d_off"] = True
    flopy.mf6.ModflowGwtdsp(gwt, **dsp)
    flopy.mf6.ModflowGwtic(gwt, strt=[np.full((nrow, ncol), c) for c in C0])
    src = [("RCH-1", "AUX", "TDS"), ("RIV-1", "AUX", "TDS"), ("GHB-W", "AUX", "TDS"),
           ("GHB-E", "AUX", "TDS"), ("GHB-B", "AUX", "TDS")]
    evt_mode = v.get("evt_mode", "AUXMIXED")
    if evt_mode in ("AUX", "AUXMIXED"):
        src.append(("EVT-1", evt_mode, "TDS"))
    if v.get("drop_ghb_b"):
        src = [s for s in src if s[0] != "GHB-B"]
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
                           printrecord=[("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("MF6 failed: " + " | ".join(buf[-5:]))
    return post(ws, gwf, gwt, d, cell, v)


def post(ws, gwf, gwt, d, cell, v) -> dict:
    cbc = gwf.output.budget()
    ucn = gwt.output.concentration()
    gcb = gwt.output.budget()
    times = np.array(ucn.get_times())
    kk = ucn.get_kstpkper()
    nm = len(d["months"])
    vol, mass = np.zeros(nm), np.zeros(nm)
    neg_ssm, sto_net = np.zeros(nm), np.zeros(nm)
    tprev = 0.0
    for it, (ks, kp) in enumerate(kk):
        t = times[it]
        dt = t - tprev
        tprev = t
        if kp == 0:
            continue
        m = kp - 1
        q = cbc.get_data(kstpkper=(ks, kp), text="DRN")[0]
        conc = ucn.get_data(kstpkper=(ks, kp)).ravel()
        out = -q["q"]
        vol[m] += np.sum(out) * dt
        mass[m] += np.sum(out * np.maximum(conc[q["node"] - 1], 0.0)) * dt   # SSM: no outflow mass at C<0
        r = gcb.get_data(kstpkper=(ks, kp), text="SOURCE-SINK MIX")[0]
        neg_ssm[m] += -np.sum(r["q"][r["q"] < 0]) * dt
        st = gcb.get_data(kstpkper=(ks, kp), text="STORAGE-AQUEOUS")[0].ravel()
        sto_net[m] += -np.sum(st) * dt        # MF6 storage term: negative = mass going INTO storage
    year = np.array([int(mm[:4]) for mm in d["months"]])
    s45 = year == 2045
    res = {
        "drain_tds_2045_mg_per_L": float(mass[s45].sum() / vol[s45].sum()),
        "drain_salt_2045_tonnes": float(mass[s45].sum() / 1e6),
        "salt_storage_gain_2026_2045_tonnes": float(sto_net.sum() / 1e6),
    }
    if v.get("budget_all_negative_ssm"):
        res["drain_salt_2045_tonnes"] = float(neg_ssm[s45].sum() / 1e6)
    if v.get("storage_sign_flip"):
        res["salt_storage_gain_2026_2045_tonnes"] = -res["salt_storage_gain_2026_2045_tonnes"]
    if v.get("arith_mean_conc"):
        cm = []
        for it, (ks, kp) in enumerate(kk):
            if kp == 0 or not s45[kp - 1]:
                continue
            q = cbc.get_data(kstpkper=(ks, kp), text="DRN")[0]
            cm.append(np.mean(ucn.get_data(kstpkper=(ks, kp)).ravel()[q["node"] - 1]))
        res["drain_tds_2045_mg_per_L"] = float(np.mean(cm))
    cend = ucn.get_data(kstpkper=kk[-1])
    wells = {f["properties"]["id"]: f for f in d["gj"]["features"] if f["properties"]["kind"] == "monitoring_well"}
    x, y = wells["MW-3"]["geometry"]["coordinates"]
    z = wells["MW-3"]["properties"]["screen_mid_elev_m"]
    lay = int(np.searchsorted(-np.array(BOTM), -z))
    res["mw3_tds_end2045_mg_per_L"] = float(cend[lay, int((LY - y) // cell), int(x // cell)])
    res["_monthly_drain_tds"] = (mass / np.maximum(vol, 1e-12)).tolist()
    res["_cmin"], res["_cmax"] = float(ucn.get_alldata().min()), float(ucn.get_alldata().max())
    return res


def main():
    r = build_run(HERE / "ws")
    ans = {k: round(r[k], 3) for k in KEYS}
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2) + "\n")
    print(json.dumps(ans, indent=2), "cmin/cmax", r["_cmin"], r["_cmax"])
    return r


if __name__ == "__main__":
    main()
