"""XTH03 reference: Maple Plaza PCE -> TCE -> cis-DCE -> VC plume (GWF + 4 GWT in one simulation, MF6 API coupling).

Each daughter model has an SRC package covering every cell; during every time step, after the parent's
solution has converged, the daughter's SRC mass rates (input array SMASSRATE) are set through the MF6 API to
    yield * k_parent * (theta + rho_b*Kd_parent) * max(C_parent, 0) * V_cell        (mg/d with C in ug/L)
and then the daughter is solved (implicit sequential coupling; parents never depend on daughters).
The PCE source is an SRC mass loading (annual DNAPL dissolution rate split over the source cells).
Note: the GWT 'API' package of MF6 6.8.1 cannot be used (it requires an NPF package and aborts).
Run: python run_ref.py (runs model.build_run in a child process, see run_one.py) -> answer.json;
python model.py does the same in-process.  build_run(ws, v) takes variant switches for traps/verify.
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import os
import shutil
from pathlib import Path

import numpy as np
import flopy
from modflowapi import ModflowApi

HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "XTH03"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LIBMF6 = "/opt/agentflopy/envs/flopy/bin/libmf6.so"

LX, LY, D0 = 800.0, 240.0, 10.0
TOP, NLAY, DZ = 30.0, 10, 3.0
KH, KV = 20.0, 2.0
H_W, H_E = 32.0, 30.4
POR, RHOB, FOC = 0.30, 1.75, 0.0015          # -, kg/L, -
SPECIES = ["PCE", "TCE", "DCE", "VC"]
MW = {"PCE": 165.83, "TCE": 131.39, "DCE": 96.94, "VC": 62.50}
KOC = {"PCE": 265.0, "TCE": 94.0, "DCE": 49.0, "VC": 18.6}   # L/kg
HALF_YR = {"PCE": 3.0, "TCE": 4.0, "DCE": 5.0, "VC": 3.0}
YEAR = 365.25
DISP = dict(alh=8.0, ath1=0.8, ath2=0.02, atv=0.02)
GPM = 3.785411784e-3 * 1440.0
T0 = 1988.0
NYEARS = 42
SRC_X, SRC_Y = (100.0, 120.0), (140.0, 160.0)    # source zone footprint (cell centres inside), layers 1-3
SRC_LAYERS = [0, 1, 2]
VC_LEVEL = 10.0

KEYS = ["vc_pw4_2030_ug_per_L", "cdce_pw4_2030_ug_per_L", "vc_pw4_peak_ug_per_L", "year_vc_pw4_first_exceeds_10_ug_per_L"]


def lam(sp):
    return np.log(2.0) / (HALF_YR[sp] * YEAR)


def kd(sp):
    return KOC[sp] * FOC


def read_inputs():
    src = {int(r["year"]): float(r["pce_dissolution_kg_per_yr"]) for r in csv.DictReader(open(INP / "pce_source_history.csv"))}
    wells = {r["id"]: r for r in csv.DictReader(open(INP / "wells.csv"))}
    return src, wells


def setup(v):
    ref = int(v.get("refine", 1))
    nsub = int(v.get("nsub", 1))
    d = D0 / ref
    g = dict(d=d, ncol=int(LX / d), nrow=int(LY / d), nsub=nsub)
    g["perlen"] = YEAR / 4.0
    g["nper"] = NYEARS * 4
    return g


def cell_of(x, y, g):
    return int((LY - y) // g["d"]), int(x // g["d"])


def build(ws, g, wells, src, v):
    ws = Path(ws)
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    nrow, ncol, d = g["nrow"], g["ncol"], g["d"]
    sim = flopy.mf6.MFSimulation(sim_name="mp", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=g["nper"], perioddata=[(g["perlen"], g["nsub"], 1.0)] * g["nper"],
                          time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-7, inner_dvclose=1e-9, linear_acceleration="cg")
    botm = [TOP - DZ * (k + 1) for k in range(NLAY)]
    dis = dict(nlay=NLAY, nrow=nrow, ncol=ncol, delr=d, delc=d, top=TOP, botm=botm)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=KH, k33=KV, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=31.0)
    chd = [((k, i, 0), H_W) for k in range(NLAY) for i in range(nrow)] + \
          [((k, i, ncol - 1), H_E) for k in range(NLAY) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: chd})
    pw = wells["PW-4"]
    r, c = cell_of(float(pw["x_m"]), float(pw["y_m"]), g)
    ztop, zbot = float(pw["top_screen_elev_m"]), float(pw["bottom_screen_elev_m"])
    lays = [k for k in range(NLAY) if botm[k] < ztop - 1e-9 and (TOP - DZ * k) > zbot + 1e-9]
    q = float(pw["rate_gpm"]) * GPM
    start = dt.date.fromisoformat(pw["start_date"])
    i_on = int(round(((start - dt.date(1988, 1, 1)).days / YEAR) * 4))
    conn = [(0, i, (k, r, c), min(ztop, TOP - DZ * k), max(zbot, botm[k]), 0.0, 0.0) for i, k in enumerate(lays)]
    mawpd = {0: [(0, "STATUS", "INACTIVE")], i_on: [(0, "STATUS", "ACTIVE"), (0, "RATE", -q)]}
    flopy.mf6.ModflowGwfmaw(gwf, pname="MAW-1", packagedata=[(0, 0.15, zbot, 31.0, "THIEM", len(lays))],
                            connectiondata=conn, perioddata=mawpd,
                            observations={"maw.csv": [("q", "RATE", 1)]})
    g["pw_cells"] = [(k, r, c) for k in lays]
    sw = wells["SW-1"]
    rs, cs = cell_of(float(sw["x_m"]), float(sw["y_m"]), g)
    zmid = 0.5 * (float(sw["top_screen_elev_m"]) + float(sw["bottom_screen_elev_m"]))
    ks = int((TOP - zmid) // DZ)
    yrs = T0 + (np.arange(g["nper"]) * g["perlen"]) / YEAR
    m_v = np.array([src[int(np.floor(y + 1e-9))] * 1.0e6 / YEAR for y in yrs])   # kg/yr -> mg/d (ug/L*m3/d)
    src_cells = [(k, i, j) for k in SRC_LAYERS for i in range(nrow) for j in range(ncol)
                 if SRC_X[0] < (j + 0.5) * d < SRC_X[1] and SRC_Y[0] < LY - (i + 0.5) * d < SRC_Y[1]]
    allcells = [(k, i, j) for k in range(NLAY) for i in range(nrow) for j in range(ncol)]
    for isp, sp in enumerate(SPECIES):
        nm = sp.lower()
        gwt = flopy.mf6.ModflowGwt(sim, modelname=nm)
        dvc = v.get("dvclose", 1e-3)
        imst = flopy.mf6.ModflowIms(sim, filename=f"{nm}.ims", linear_acceleration="bicgstab", outer_dvclose=dvc,
                                    inner_dvclose=dvc / 10.0, rcloserecord=[v.get("rclose", 1e-1), "strict"],
                                    outer_maximum=200, inner_maximum=500)
        sim.register_ims_package(imst, [nm])
        flopy.mf6.ModflowGwtdis(gwt, **dis)
        mst = dict(porosity=POR, sorption="linear", bulk_density=RHOB, distcoef=kd(sp), decay=lam(sp),
                   decay_sorbed=lam(sp))
        if v.get("no_sorption_kw"):
            mst.pop("sorption")
        if not v.get("no_decay_kw"):
            mst["first_order_decay"] = True
        else:
            # trap: arrays without the keyword are ignored by MF6 (traps/evidence_mst_keywords.py shows the result is
            # identical to no decay); the arrays are dropped here because DECAY without FIRST_ORDER_DECAY made
            # libmf6 6.8.1 abort ('double free or corruption') mid-run when driven through the API
            # emulated as zero rates with the keyword on (same physics as MF6 ignoring the arrays)
            mst["first_order_decay"] = True
            mst["decay"] = 0.0
            mst["decay_sorbed"] = 0.0
        flopy.mf6.ModflowGwtmst(gwt, **mst)
        flopy.mf6.ModflowGwtadv(gwt, scheme=v.get("scheme", "tvd"))
        dsp = dict(v.get("disp", DISP))
        if v.get("atv_only"):
            dsp.pop("ath2")
        if "atv_value" in v:
            dsp["atv"] = v["atv_value"]
        flopy.mf6.ModflowGwtdsp(gwt, **dsp)
        flopy.mf6.ModflowGwtic(gwt, strt=0.0)
        flopy.mf6.ModflowGwtssm(gwt)
        flopy.mf6.ModflowGwtmwt(gwt, flow_package_name="MAW-1", pname="MWT-1", packagedata=[(0, 0.0)],
                                observations={f"{nm}_mwt.csv": [("pw4", "CONCENTRATION", 1)]})
        obs = [("sw1", "CONCENTRATION", (ks, rs, cs))] + [(f"pwl{k + 1}", "CONCENTRATION", cc)
                                                          for k, cc in zip(lays, g["pw_cells"])]
        flopy.mf6.ModflowUtlobs(gwt, continuous={f"{nm}_obs.csv": obs})
        if isp == 0:
            spd = {ip: [(cc, float(m_v[ip]) / len(src_cells)) for cc in src_cells] for ip in range(g["nper"])
                   if ip == 0 or m_v[ip] != m_v[ip - 1]}
            flopy.mf6.ModflowGwtsrc(gwt, pname="SRC-PCE", stress_period_data=spd)
        else:
            flopy.mf6.ModflowGwtsrc(gwt, pname="SRC-1", maxbound=len(allcells),
                                    stress_period_data={0: [(cc, 0.0) for cc in allcells]})
        flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{nm}.ucn", saverecord=[("CONCENTRATION", "LAST")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb=nm, filename=f"gwf_{nm}.gwfgwt")
    sim.write_simulation(silent=True)
    return sim


def production_factor(parent, daughter, v):
    y = 1.0 if v.get("no_yield") else MW[daughter] / MW[parent]
    cap = POR if v.get("dissolved_only_production") else POR + RHOB * kd(parent)
    return y * lam(parent) * cap


def run_api(ws, g, v):
    ws = Path(ws)
    mf6 = ModflowApi(LIBMF6, working_directory=str(ws))
    mf6.initialize()
    try:
        nsol = mf6.get_subcomponent_count()
        assert nsol == 1 + len(SPECIES)
        vcell = g["d"] * g["d"] * DZ
        ncell = NLAY * g["nrow"] * g["ncol"]       # X also holds the MWT well unknown after the cells
        x = {sp: mf6.get_value_ptr(mf6.get_var_address("X", sp.upper())) for sp in SPECIES}
        rate = {sp: mf6.get_value_ptr(f"__INPUT__/{sp.upper()}/SRC-1/SMASSRATE") for sp in SPECIES[1:]}
        fac = {SPECIES[i + 1]: production_factor(SPECIES[i], SPECIES[i + 1], v) * vcell for i in range(3)}
        tend = mf6.get_end_time()
        while mf6.get_current_time() < tend - 1e-6:
            mf6.prepare_time_step(mf6.get_time_step())
            if v.get("lagged_coupling"):           # trap: production from the previous step's parent field
                for i in range(3):
                    dn, pa = SPECIES[i + 1], SPECIES[i]
                    rate[dn][:] = fac[dn] * np.maximum(x[pa][:ncell], 0.0)
            for isol in range(1, nsol + 1):
                if isol >= 3 and not v.get("lagged_coupling"):   # solutions: 1 gwf, 2 pce, 3 tce, 4 dce, 5 vc
                    dn, pa = SPECIES[isol - 2], SPECIES[isol - 3]
                    rate[dn][:] = fac[dn] * np.maximum(x[pa][:ncell], 0.0)
                mf6.prepare_solve(isol)
                ok = False
                for _ in range(300):
                    if mf6.solve(isol):
                        ok = True
                        break
                mf6.finalize_solve(isol)
                if not ok:
                    raise RuntimeError(f"solution {isol} did not converge at t={mf6.get_current_time()}")
            mf6.finalize_time_step()
    finally:
        mf6.finalize()


def post(ws, g, v):
    ws = Path(ws)
    res = {}
    out = {}
    for sp in SPECIES:
        nm = sp.lower()
        m = np.genfromtxt(ws / f"{nm}_mwt.csv", delimiter=",", names=True)
        o = np.genfromtxt(ws / f"{nm}_obs.csv", delimiter=",", names=True)
        out[sp] = dict(t=m["time"], pw=m["PW4"], obs=o)
    if v.get("pw4_screen_mid_cell"):
        for sp in SPECIES:
            out[sp]["pw"] = out[sp]["obs"]["PWL8"]          # single cell at mid-screen instead of the well
    t = out["VC"]["t"]
    yr = T0 + t / YEAR
    vc = out["VC"]["pw"]
    res["vc_pw4_2030_ug_per_L"] = float(vc[-1])
    res["cdce_pw4_2030_ug_per_L"] = float(out["DCE"]["pw"][-1])
    res["vc_pw4_peak_ug_per_L"] = float(vc.max())
    above = np.where(vc > VC_LEVEL)[0]
    if above.size and above[0] > 0:
        i = above[0]
        res["year_vc_pw4_first_exceeds_10_ug_per_L"] = float(yr[i - 1] + (VC_LEVEL - vc[i - 1]) / (vc[i] - vc[i - 1]) * (yr[i] - yr[i - 1]))
    else:
        res["year_vc_pw4_first_exceeds_10_ug_per_L"] = float("nan")
    res["_pw4"] = {sp: out[sp]["pw"].tolist() for sp in SPECIES}
    res["_years"] = yr.tolist()
    return res


def build_run(ws: str | os.PathLike, v: dict | None = None) -> dict:
    v = dict(v or {})
    g = setup(v)
    src, wells = read_inputs()
    build(ws, g, wells, src, v)
    run_api(ws, g, v)
    return post(ws, g, v)


def main():
    r = build_run(HERE / "ws")
    ans = {k: round(r[k], 4) for k in KEYS}
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2) + "\n")
    print(json.dumps(ans, indent=2))
    return r


if __name__ == "__main__":
    main()
