"""XTH05 reference: Mill Creek trout stream and the Hollow Valley Foods warm-water infiltration basin.

GWF (3 layers, SFR, WEL basin, RCH, GHB) + GWE (EST, CND, SSM, SFE), monthly 2026-2030.
Model units: feet, days, deg C (inputs in US units are converted; answers reported in deg F).
Run: python model.py -> answer.json.  build_run(ws, v) with variant switches (traps / verify).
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
from matplotlib.path import Path as MPath

HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "XTH05"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

LX, LY, D0 = 4000.0, 2000.0, 50.0             # ft
TOP, BOTM = 520.0, [495.0, 470.0, 420.0]
KH, KV = [150.0, 60.0, 10.0], [15.0, 6.0, 1.0]
SY, SS = 0.20, 2e-6
GHB_S = dict(head=518.0, dist=500.0)          # external head and distance to it (ft)
GHB_N = dict(head=506.0, dist=500.0)
T_GW_F = 52.0                                 # regional groundwater, recharge water temperature (deg F)
RCH_IN_YR = 14.0
# stream
RW, SLOPE, Z0, MANN, BED_K, BED_T = 30.0, 0.002, 512.0, 0.035, 3.0, 1.5
EVAP_IN_D = {5: 0.12, 6: 0.12, 7: 0.12, 8: 0.12, 9: 0.12}       # other months 0.04 in/d
EVAP_OTHER = 0.04
# thermal (as reported, US units)
POR = 0.28
RHO_DRY_LBFT3 = 118.0
CS_BTU_LB_F = 0.20
LAM_BULK_BTU = 1.40          # BTU/(hr ft F), water-saturated aquifer, bulk
LAM_W_BTU = 0.35             # BTU/(hr ft F), water
KTF_BTU, RBTH_FT = 0.80, 1.5  # streambed
ALPHA = dict(alh=20.0, ath1=2.0, ath2=0.2, atv=0.2)  # ft
# conversions
FT3_M3 = 0.3048 ** 3
LB_KG = 0.45359237
BTU_HR_FT_F_TO_W_M_K = 1.730735
J_KG_K_PER_BTU_LB_F = 4186.8
GPM_FT3D = 0.133680556 * 1440.0
CFS_FT3D = 86400.0

KEYS = ["gage_temp_aug2030_F", "basin_warming_at_gage_aug2030_F", "gw_discharge_to_creek_aug2030_cfs",
        "bw2_temp_end_aug2030_F"]


def f2c(f):
    return (np.asarray(f, dtype=float) - 32.0) / 1.8


def c2f(c):
    return np.asarray(c, dtype=float) * 1.8 + 32.0


def read_inputs():
    up = list(csv.DictReader(open(INP / "mill_creek_upstream_2026_2030.csv")))
    ds = {r["month"]: r for r in csv.DictReader(open(INP / "hvf_basin_discharge_2026_2030.csv"))}
    gj = json.load(open(INP / "site_features.geojson"))
    rows = []
    for r in up:
        y, m = int(r["month"][:4]), int(r["month"][5:])
        rows.append(dict(month=r["month"], y=y, m=m, nd=calendar.monthrange(y, m)[1],
                         qin=float(r["flow_cfs"]) * CFS_FT3D, tin=float(f2c(float(r["water_temp_F"]))),
                         qb=float(ds[r["month"]]["discharge_gpm"]) * GPM_FT3D,
                         tb=float(f2c(float(ds[r["month"]]["discharge_temp_F"])))))
    return rows, gj


def thermal(v, L=1.0):
    """EST/CND/SFE inputs; L = model length unit per foot (1 for feet, 0.3048 for metres)."""
    vol = FT3_M3 if L == 1.0 else 1.0                    # m3 per model volume unit
    rho_dry = RHO_DRY_LBFT3 * LB_KG / FT3_M3 * vol         # kg per model volume
    rho_grain = rho_dry / (1.0 - POR)
    lam_b = LAM_BULK_BTU * BTU_HR_FT_F_TO_W_M_K
    lam_w = LAM_W_BTU * BTU_HR_FT_F_TO_W_M_K
    kts = (lam_b - POR * lam_w) / (1.0 - POR)
    kconv = (lambda k: k * 86400.0 * 0.3048) if L == 1.0 else (lambda k: k * 86400.0)
    p = dict(rho_w=1000.0 * vol, cp_w=4184.0, rho_s=rho_grain, cp_s=CS_BTU_LB_F * J_KG_K_PER_BTU_LB_F,
             ktw=kconv(lam_w), kts=kconv(kts), ktf=kconv(KTF_BTU * BTU_HR_FT_F_TO_W_M_K), latent=0.0)
    if v.get("density_solid_bulk"):
        p["rho_s"] = rho_dry
    if v.get("kts_bulk"):
        p["kts"] = kconv(lam_b)
    if v.get("conductivity_per_hour"):           # BTU/hr converted as if it were per day
        for k in ("ktw", "kts", "ktf"):
            p[k] /= 24.0
    return p


def build_run(ws: str | os.PathLike, v: dict | None = None) -> dict:
    v = dict(v or {})
    rows, gj = read_inputs()
    ref = int(v.get("refine", 1))
    d = D0 / ref
    ncol, nrow, nlay = int(LX / d), int(LY / d), 3
    L = 0.3048 if v.get("metres") else 1.0              # model length units per foot
    nstp = int(v.get("nstp", 6))
    ws = Path(ws)
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    sim = flopy.mf6.MFSimulation(sim_name="mc", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(rows), perioddata=[(float(r["nd"]), nstp, 1.0) for r in rows],
                          time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         linear_acceleration="bicgstab", outer_maximum=200)
    dis = dict(nlay=nlay, nrow=nrow, ncol=ncol, delr=d * L, delc=d * L, top=TOP * L, botm=[b * L for b in BOTM],
               length_units="meters" if v.get("metres") else "feet")
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=[k * L for k in KH], k33=[k * L for k in KV],
                            save_specific_discharge=True,
                            save_saturation=True)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], sy=SY, ss=SS / L, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=513.0 * L)
    tgw = float(f2c(T_GW_F))
    if v.get("gw_temp_unconverted"):
        tgw = T_GW_F                                  # 52 (deg F) entered as deg C
    ghb = []
    for k in range(nlay):
        thick = (TOP if k == 0 else BOTM[k - 1]) - BOTM[k]
        if k == 0:
            thick = 513.0 - BOTM[0]
        for j in range(ncol):
            ghb.append(((k, nrow - 1, j), GHB_S["head"] * L, KH[k] * d * thick / GHB_S["dist"] * L * L, tgw))
            ghb.append(((k, 0, j), GHB_N["head"] * L, KH[k] * d * thick / GHB_N["dist"] * L * L, tgw))
    flopy.mf6.ModflowGwfghb(gwf, pname="GHB-1", stress_period_data={0: ghb}, auxiliary=["TEMPERATURE"])
    flopy.mf6.ModflowGwfrcha(gwf, pname="RCH-1", recharge=RCH_IN_YR / 12.0 / 365.25 * L, auxiliary=["TEMPERATURE"],
                             aux={0: [tgw]})
    # basin cells (cell centres inside the polygon), layer 1
    poly = [f for f in gj["features"] if f["properties"]["kind"] == "infiltration_basin"][0]
    pth = MPath(np.array(poly["geometry"]["coordinates"][0]))
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    XC, YC = np.meshgrid(xc, yc)
    inside = pth.contains_points(np.c_[XC.ravel(), YC.ravel()]).reshape(nrow, ncol)
    bcells = [(0, i, j) for i in range(nrow) for j in range(ncol) if inside[i, j]]
    if not v.get("no_basin") or v.get("baseline_ambient_water"):
        amb = v.get("no_basin") and v.get("baseline_ambient_water")
        wel = {ip: [(c, r["qb"] / len(bcells) * L ** 3, tgw if amb else r["tb"]) for c in bcells]
               for ip, r in enumerate(rows)}
        flopy.mf6.ModflowGwfwel(gwf, pname="WEL-1", stress_period_data=wel, auxiliary=["TEMPERATURE"])
    # stream
    cl = [f for f in gj["features"] if f["properties"]["kind"] == "creek_centreline"][0]
    (x0, y0), (x1, _) = cl["geometry"]["coordinates"]
    srow = int((LY - y0) // d)
    nreach = ncol
    pdata, conn = [], []
    for r in range(nreach):
        xm = (r + 0.5) * d
        rtp = Z0 - SLOPE * xm
        nc = (r > 0) + (r < nreach - 1)
        pdata.append((r, (0, srow, r), d * L, RW * L, SLOPE, rtp * L, BED_T * L, BED_K * L, MANN, nc, 1.0, 0))
        c = [r]
        if r > 0:
            c.append(r - 1)
        if r < nreach - 1:
            c.append(-(r + 1))
        conn.append(c)
    sfr_pd, sfe_pd = {}, {}
    for ip, rr in enumerate(rows):
        ev = EVAP_IN_D.get(rr["m"], EVAP_OTHER) / 12.0
        sfr_pd[ip] = [(0, "INFLOW", rr["qin"] * L ** 3)] + [(r, "EVAPORATION", ev * L) for r in range(nreach)]
        sfe_pd[ip] = [] if v.get("sfe_inflow_temp_missing") else [(0, "INFLOW", rr["tin"])]
    flopy.mf6.ModflowGwfsfr(gwf, pname="SFR-1", nreaches=nreach, packagedata=pdata, connectiondata=conn,
                            perioddata=sfr_pd, save_flows=True,
                            **({} if v.get("sfr_conversion_default") else
                               dict(length_conversion=1.0 if v.get("metres") else 3.28081, time_conversion=86400.0)))
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")])

    p = thermal(v, L)
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", outer_dvclose=1e-5,
                               inner_dvclose=1e-7, rcloserecord=[1.0e6, "strict"], outer_maximum=200,
                               inner_maximum=500)
    sim.register_ims_package(ims, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    est = dict(porosity=POR, heat_capacity_solid=p["cp_s"], density_solid=p["rho_s"],
               heat_capacity_water=p["cp_w"], density_water=p["rho_w"],
               latent_heat_vaporization=p["latent"])
    if v.get("ft_density_water_default"):
        est.pop("density_water")                 # MF6 default 1000 (kg/m3) left in a feet model
    if v.get("latent_heat_default"):
        est.pop("latent_heat_vaporization")      # MF6 default 2,453,500 J/kg
    flopy.mf6.ModflowGweest(gwe, **est)
    alpha = {k: a * L for k, a in ALPHA.items()}
    if v.get("atv_only"):
        alpha.pop("ath2")
    cnd = dict(ktw=p["ktw"], kts=p["kts"], **alpha)
    if not v.get("xt3d_on"):
        cnd["xt3d_off"] = True
    flopy.mf6.ModflowGwecnd(gwe, **cnd)
    flopy.mf6.ModflowGweadv(gwe, scheme=v.get("scheme", "utvd"))
    flopy.mf6.ModflowGweic(gwe, strt=tgw)
    src = [("GHB-1", "AUX", "TEMPERATURE"), ("RCH-1", "AUX", "TEMPERATURE")]
    if not v.get("no_basin") or v.get("baseline_ambient_water"):
        src.append(("WEL-1", "AUX", "TEMPERATURE"))
    if v.get("rch_not_in_ssm"):
        src = [s for s in src if s[0] != "RCH-1"]
    flopy.mf6.ModflowGwessm(gwe, sources=src)
    flopy.mf6.ModflowGwesfe(gwe, flow_package_name="SFR-1", pname="SFE-1",
                            packagedata=[(r, float(f2c(55.0)), p["ktf"], RBTH_FT * L) for r in range(nreach)],
                            reachperioddata=sfe_pd,
                            observations={"sfe.csv": [("tgage", "TEMPERATURE", nreach)]})
    gj_w = [f for f in gj["features"] if f["properties"]["kind"] == "monitoring_well"][0]
    xw, yw = gj_w["geometry"]["coordinates"]
    zw = gj_w["properties"]["screen_mid_elev_ft"]
    kw = 0 if zw > BOTM[0] else (1 if zw > BOTM[1] else 2)
    flopy.mf6.ModflowUtlobs(gwe, continuous={"gwe_obs.csv": [("bw2", "TEMPERATURE", (kw, int((LY - yw) // d), int(xw // d)))]})
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("MF6 failed: " + " | ".join(buf[-6:]))
    return post(ws, gwf, rows, L)


def post(ws, gwf, rows, L=1.0):
    s = np.genfromtxt(ws / "sfe.csv", delimiter=",", names=True)
    o = np.genfromtxt(ws / "gwe_obs.csv", delimiter=",", names=True)
    t = s["time"]
    dt = np.diff(np.r_[0.0, t])
    ends = np.cumsum([r["nd"] for r in rows])
    month = np.array([rows[i]["month"] for i in np.searchsorted(ends, t - 1e-6)])
    aug = month == "2030-08"
    res = {"gage_temp_aug2030_F": float(c2f(np.sum(s["TGAGE"][aug] * dt[aug]) / np.sum(dt[aug]))),
           "bw2_temp_end_aug2030_F": float(c2f(o["BW2"][np.where(aug)[0][-1]]))}
    # groundwater discharge to the creek, August 2030 (time-weighted mean, cfs)
    cbc = gwf.output.budget()
    kk = cbc.get_kstpkper()
    q = []
    for i in np.where(aug)[0]:
        rec = cbc.get_data(kstpkper=kk[i], text="SFR")[0]
        q.append(-np.sum(rec["q"]))           # GWF SFR term: negative = aquifer -> stream
    q = np.array(q)
    res["gw_discharge_to_creek_aug2030_cfs"] = float(np.sum(q * dt[aug]) / np.sum(dt[aug]) / CFS_FT3D / L ** 3)
    res["_tgage_F"] = c2f(s["TGAGE"]).tolist()
    res["_time"] = t.tolist()
    return res


def run_pair(ws, v=None):
    v = dict(v or {})
    a = build_run(Path(ws) / "with_basin", v)
    b = build_run(Path(ws) / "no_basin", dict(v, no_basin=True))
    a["basin_warming_at_gage_aug2030_F"] = a["gage_temp_aug2030_F"] - b["gage_temp_aug2030_F"]
    a["_baseline"] = {k: b[k] for k in ("gage_temp_aug2030_F", "gw_discharge_to_creek_aug2030_cfs", "bw2_temp_end_aug2030_F")}
    return a


def main():
    r = run_pair(HERE / "ws")
    ans = {k: round(r[k], 4) for k in KEYS}
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2) + "\n")
    print(json.dumps(ans, indent=2), r["_baseline"])
    return r


if __name__ == "__main__":
    main()
