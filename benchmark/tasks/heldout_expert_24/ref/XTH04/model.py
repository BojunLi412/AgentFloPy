"""XTH04 reference: Utrecht Science Park building Z ATES doublet (GWF + GWE, MAW + MWE), May 2025 - Apr 2030.

Run: python model.py -> answer.json.  build_run(ws, v) takes variant switches used by traps/ and verify.py.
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
INP = HERE.parents[1] / "inputs" / "XTH04"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

LX, LY, D0 = 600.0, 400.0, 10.0
TOP = -20.0
BOT_UC = [-26.0, -31.0, -35.0, -38.0, -39.0, -40.0]          # upper clay
BOT_AQ = [-45.0, -50.0, -55.0, -60.0, -65.0, -70.0]          # aquifer (sand)
BOT_LC = [-71.0, -73.0, -78.0, -90.0]                      # lower clay
BOTM = BOT_UC + BOT_AQ + BOT_LC
NL = len(BOTM)
IS_AQ = np.array([0] * 6 + [1] * 6 + [0] * 4, dtype=bool)
K_SAND, KV_SAND, K_CLAY, KV_CLAY = 25.0, 5.0, 0.01, 0.002
H_W, H_E = 2.20, 1.90
T_AMB = 11.5
# thermal data as reported (per material)
SAND = dict(n=0.35, rho_dry=1720.0, cs=840.0, lam_bulk=2.6)   # kg/m3 dry bulk density, J/kg/K, W/m/K
CLAY = dict(n=0.45, rho_dry=1460.0, cs=920.0, lam_bulk=1.5)
LAM_W, RHO_W, CP_W = 0.6, 1000.0, 4184.0
ALPHA = dict(alh=5.0, ath1=0.5, ath2=0.05, atv=0.05)
ALPHA_SMALL = dict(alh=1.0, ath1=0.1, ath2=0.01, atv=0.01)        # development comparison only
WELLS = {"W": (305.0, 305.0), "C": (305.0, 105.0)}
R_WELL = 0.25
SPD = 86400.0

KEYS = ["warm_extraction_temp_winter5_C", "warm_recovery_efficiency_cycle5", "cold_extraction_temp_summer5_C",
        "warm_bubble_radius_14C_east_m", "clay_temp_m38p5_above_W_end_sep2029_C", "clay_temp_m33_above_W_end_sep2029_C"]


def read_ops(fix_degF: bool = True):
    rows = list(csv.DictReader(open(INP / "ates_operation_2025_2030.csv")))
    out = []
    for r in rows:
        y, m = int(r["month"][:4]), int(r["month"][5:])
        nd = calendar.monthrange(y, m)[1]
        vol = float(r["warm_well_net_injection_m3"])
        tw = float(r["warm_well_injection_temp_C"]) if r["warm_well_injection_temp_C"] else None
        tc = float(r["cold_well_injection_temp_C"]) if r["cold_well_injection_temp_C"] else None
        if fix_degF and tw is not None and tw > 40.0:
            tw = (tw - 32.0) / 1.8                # summer 2027 delivered in degF
        out.append(dict(month=r["month"], y=y, m=m, nd=nd, vol=vol, tw=tw, tc=tc))
    return out


def material_props(v):
    """EST/CND inputs per layer derived from the reported data."""
    por, rhos, cps, kts = [], [], [], []
    for aq in IS_AQ:
        mat = SAND if aq else CLAY
        por.append(mat["n"])
        cps.append(mat["cs"])
        if v.get("density_solid_is_bulk"):
            rhos.append(mat["rho_dry"])                         # SEAWAT/MT3D-style bulk density
        else:
            rhos.append(mat["rho_dry"] / (1.0 - mat["n"]))       # grain density
        if v.get("kts_is_bulk"):
            kts.append(mat["lam_bulk"])
        else:
            kts.append((mat["lam_bulk"] - mat["n"] * LAM_W) / (1.0 - mat["n"]))
    f = 1.0 if v.get("conductivity_not_per_day") else SPD
    return dict(por=por, rhos=rhos, cps=cps, kts=[k * f for k in kts], ktw=LAM_W * f)


def build_run(ws: str | os.PathLike, v: dict | None = None) -> dict:
    v = dict(v or {})
    ops = read_ops(fix_degF=not v.get("degF_uncorrected"))
    ref = int(v.get("refine", 1))
    d = D0 / ref
    ncol, nrow = int(LX / d), int(LY / d)
    nstp = int(v.get("nstp", 6))
    ws = Path(ws)
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    sim = flopy.mf6.MFSimulation(sim_name="ates", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(ops), perioddata=[(float(o["nd"]), nstp, 1.0) for o in ops],
                          time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-7, inner_dvclose=1e-9, linear_acceleration="cg")
    dis = dict(nlay=NL, nrow=nrow, ncol=ncol, delr=d, delc=d, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    kh = [K_SAND if a else K_CLAY for a in IS_AQ]
    kv = [KV_SAND if a else KV_CLAY for a in IS_AQ]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=kh, k33=kv, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=2.0)
    aq = [k for k in range(NL) if IS_AQ[k]]
    chd = [((k, i, 0), H_W, T_AMB) for k in aq for i in range(nrow)] + \
          [((k, i, ncol - 1), H_E, T_AMB) for k in aq for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, pname="CHD-1", stress_period_data={0: chd}, auxiliary=["TEMPERATURE"])
    cells = {w: (int((LY - y) // d), int(x // d)) for w, (x, y) in WELLS.items()}
    pkd, conn = [], []
    for iw, w in enumerate(["W", "C"]):
        r, c = cells[w]
        pkd.append((iw, R_WELL, BOT_AQ[-1], 2.0, "THIEM", len(aq)))
        for j, k in enumerate(aq):
            conn.append((iw, j, (k, r, c), BOTM[k - 1], BOTM[k], 0.0, 0.0))
    mawpd, mwepd = {}, {}
    for ip, o in enumerate(ops):
        q = o["vol"] / o["nd"]
        mawpd[ip] = [(0, "RATE", q), (1, "RATE", -q)]
        tw = o["tw"] if o["tw"] is not None else T_AMB
        tc = o["tc"] if o["tc"] is not None else T_AMB
        mwepd[ip] = [(0, "RATE", tw), (1, "RATE", tc)]
    flopy.mf6.ModflowGwfmaw(gwf, pname="MAW-1", packagedata=pkd, connectiondata=conn, perioddata=mawpd,
                            save_flows=True, observations={"maw.csv": [("qW", "RATE", 1), ("qC", "RATE", 2)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])

    p = material_props(v)
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", outer_dvclose=v.get("dvclose", 1e-5),
                               inner_dvclose=1e-7, rcloserecord=[1.0e6, "strict"], outer_maximum=200,
                               inner_maximum=500)
    sim.register_ims_package(ims, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweest(gwe, porosity=p["por"], heat_capacity_solid=p["cps"], density_solid=p["rhos"],
                            density_water=RHO_W, heat_capacity_water=CP_W)
    alpha = dict(ALPHA_SMALL if v.get("alpha_small") else ALPHA)
    if v.get("atv_only"):
        alpha.pop("ath2")
    flopy.mf6.ModflowGwecnd(gwe, ktw=p["ktw"], kts=p["kts"], **alpha)
    flopy.mf6.ModflowGweadv(gwe, scheme=v.get("scheme", "utvd"))
    flopy.mf6.ModflowGweic(gwe, strt=T_AMB)
    src = [] if v.get("chd_not_in_ssm") else [("CHD-1", "AUX", "TEMPERATURE")]
    if v.get("mwe_rate_temp_missing"):
        mwepd = {ip: [] for ip in mwepd}
    flopy.mf6.ModflowGwessm(gwe, sources=src)
    flopy.mf6.ModflowGwemwe(gwe, flow_package_name="MAW-1", pname="MWE-1",
                            packagedata=[(0, T_AMB, 0.0, 0.1), (1, T_AMB, 0.0, 0.1)], mweperioddata=mwepd,
                            observations={"mwe.csv": [("tW", "TEMPERATURE", 1), ("tC", "TEMPERATURE", 2)]})
    rW, cW = cells["W"]
    kq = BOTM.index(-39.0)              # layer -38..-39, centre -38.5 m
    obs = [("clayW", "TEMPERATURE", (kq, rW, cW)), ("aqW_mid", "TEMPERATURE", (8, rW, cW)),
           ("clay3", "TEMPERATURE", (2, rW, cW)), ("clay4", "TEMPERATURE", (3, rW, cW))]
    flopy.mf6.ModflowUtlobs(gwe, continuous={"gwe_obs.csv": obs})
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("MF6 failed: " + " | ".join(buf[-6:]))
    return post(ws, ops, v, d, cells)


def post(ws, ops, v, d=D0, cells=None):
    mw = np.genfromtxt(ws / "mwe.csv", delimiter=",", names=True)
    mq = np.genfromtxt(ws / "maw.csv", delimiter=",", names=True)
    ob = np.genfromtxt(ws / "gwe_obs.csv", delimiter=",", names=True)
    t = mw["time"]
    dt = np.diff(np.r_[0.0, t])
    # month index of every time step
    ends = np.cumsum([o["nd"] for o in ops])
    mi = np.searchsorted(ends, t - 1e-6)
    month = np.array([ops[i]["month"] for i in mi])
    qW, qC = mq["QW"], mq["QC"]                     # MAW RATE obs: + injection into aquifer? see check below
    TW, TC = mw["TW"], mw["TC"]
    if v.get("cell_temp_for_well"):
        TW = ob["AQW_MID"]
    win5 = (month >= "2029-11") & (month <= "2030-03")
    sum5 = (month >= "2029-05") & (month <= "2029-09")
    ext_w = np.where(qW < 0, -qW, 0.0)
    inj_w = np.where(qW > 0, qW, 0.0)
    ext_c = np.where(qC < 0, -qC, 0.0)
    res = {}
    res["warm_extraction_temp_winter5_C"] = float(np.sum(ext_w[win5] * TW[win5] * dt[win5]) /
                                                  np.sum(ext_w[win5] * dt[win5]))
    tinj = np.array([ops[i]["tw"] if ops[i]["tw"] is not None else T_AMB for i in mi])
    e_in = np.sum(inj_w[sum5] * (tinj[sum5] - T_AMB) * dt[sum5])
    e_out = np.sum(ext_w[win5] * (TW[win5] - T_AMB) * dt[win5])
    if v.get("efficiency_vs_zero_C"):
        e_in = np.sum(inj_w[sum5] * tinj[sum5] * dt[sum5])
        e_out = np.sum(ext_w[win5] * TW[win5] * dt[win5])
    res["warm_recovery_efficiency_cycle5"] = float(e_out / e_in)
    res["cold_extraction_temp_summer5_C"] = float(np.sum(ext_c[sum5] * TC[sum5] * dt[sum5]) /
                                                  np.sum(ext_c[sum5] * dt[sum5]))
    iend = int(np.where(month == "2029-09")[0][-1])
    res["clay_temp_m38p5_above_W_end_sep2029_C"] = float(ob["CLAYW"][iend])
    res["clay_temp_m33_above_W_end_sep2029_C"] = float(ob["CLAY3"][iend])
    res["_clay4"] = float(ob["CLAY4"][iend])
    # depth-averaged aquifer temperature along the row through W, end of Sep 2029 -> distance east to 14.0 C
    ucn = flopy.utils.HeadFile(str(ws / "gwe.ucn"), text="TEMPERATURE")
    tt = ucn.get_times()
    ip = [o["month"] for o in ops].index("2029-09")
    tend = float(np.sum([o["nd"] for o in ops[:ip + 1]]))
    T = ucn.get_data(totim=tt[int(np.argmin(np.abs(np.array(tt) - tend)))])
    aq = [k for k in range(NL) if IS_AQ[k]]
    thick = np.array([BOTM[k - 1] - BOTM[k] for k in aq])
    rW, cW = cells["W"]
    prof = np.sum(T[aq, rW, :] * thick[:, None], axis=0) / thick.sum()
    xc = (np.arange(T.shape[2]) + 0.5) * d
    xw = WELLS["W"][0]
    east = xc > xw
    xe, pe = xc[east], prof[east]
    i = int(np.where(pe < 14.0)[0][0])
    res["warm_bubble_radius_14C_east_m"] = float(xe[i - 1] + (pe[i - 1] - 14.0) / (pe[i - 1] - pe[i]) * (xe[i] - xe[i - 1]) - xw)
    res["_tW"] = TW.tolist()
    res["_qW"] = qW.tolist()
    return res


def main():
    r = build_run(HERE / "ws")
    ans = {k: round(r[k], 4) for k in KEYS}
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2) + "\n")
    print(json.dumps(ans, indent=2))
    return r


if __name__ == "__main__":
    main()
