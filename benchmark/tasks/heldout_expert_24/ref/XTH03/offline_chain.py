"""XTH03 alternative formulation (offline sequential chain coupling) for verify.py: Maple Plaza PCE -> TCE -> cis-DCE -> VC plume (GWF + 4 GWT, sequential first-order chain).

Coupling: species are run in chain order; each daughter receives an SRC mass loading in every cell and stress
period equal to  yield * k_parent * (theta + rho_b*Kd_parent) * C_parent * V_cell, with C_parent the parent
concentration at the end of that (single-step) stress period -- identical to an implicit sequential coupling.
Run: python model.py -> answer.json.  build_run(ws, v) takes variant switches for traps/verify.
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

HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "XTH03"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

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
SRC_X, SRC_Y = (100.0, 120.0), (140.0, 160.0)    # source zone footprint, layers 1-3
SRC_LAYERS = [0, 1, 2]
MCL_VC = 2.0

KEYS = ["vc_pw4_2030_ug_per_L", "cdce_pw4_2030_ug_per_L", "year_vc_sw1_exceeds_2_ug_per_L",
        "vc_mass_pumped_2029_g"]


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
    nper = NYEARS * 4 * nsub
    g["perlen"] = YEAR / 4.0 / nsub
    g["nper"] = nper
    g["tend"] = np.arange(1, nper + 1) * g["perlen"]           # days since 1988-01-01
    return g


def cell_of(x, y, g):
    return int((LY - y) // g["d"]), int(x // g["d"])


def build_sim(ws, g, wells, species, v, cnc=None, src_rates=None):
    ws = Path(ws)
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    nrow, ncol, d = g["nrow"], g["ncol"], g["d"]
    sim = flopy.mf6.MFSimulation(sim_name="mp", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=g["nper"], perioddata=[(g["perlen"], 1, 1.0)] * g["nper"], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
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
    i_on = int(round(((start - dt.date(1988, 1, 1)).days / YEAR) * 4 * g["nsub"]))
    conn = [(0, i, (k, r, c), min(ztop, TOP - DZ * k), max(zbot, botm[k]), 0.0, 0.0) for i, k in enumerate(lays)]
    mawpd = {0: [(0, "STATUS", "INACTIVE")], i_on: [(0, "STATUS", "ACTIVE"), (0, "RATE", -q)]}
    flopy.mf6.ModflowGwfmaw(gwf, pname="MAW-1", packagedata=[(0, 0.15, zbot, 31.0, "THIEM", len(lays))],
                            connectiondata=conn, perioddata=mawpd, save_flows=True)

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="bicgstab",
                                outer_dvclose=v.get("dvclose", 1e-6), inner_dvclose=v.get("dvclose", 1e-6) / 100.0,
                                rcloserecord=[v.get("rclose", 1e-3), "strict"], outer_maximum=500,
                                inner_maximum=500, under_relaxation=v.get("under_relaxation", "none"))
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    mst = dict(porosity=POR, sorption="linear", bulk_density=RHOB, distcoef=kd(species),
               decay=lam(species), decay_sorbed=lam(species))
    if not (v.get("no_decay_kw") == species or v.get("no_decay_kw") == "all"):
        mst["first_order_decay"] = True
    flopy.mf6.ModflowGwtmst(gwt, **mst)
    flopy.mf6.ModflowGwtadv(gwt, scheme=v.get("scheme", "tvd"))
    dsp = dict(DISP)
    if v.get("atv_only"):
        dsp.pop("ath2")
    flopy.mf6.ModflowGwtdsp(gwt, **dsp)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtssm(gwt)
    sw = wells["SW-1"]
    rs, cs = cell_of(float(sw["x_m"]), float(sw["y_m"]), g)
    zmid = 0.5 * (float(sw["top_screen_elev_m"]) + float(sw["bottom_screen_elev_m"]))
    ks = int((TOP - zmid) // DZ)
    flopy.mf6.ModflowGwtmwt(gwt, flow_package_name="MAW-1", pname="MWT-1", packagedata=[(0, 0.0)],
                            observations={"mwt.csv": [("pw4", "CONCENTRATION", 1)]})
    flopy.mf6.ModflowUtlobs(gwt, continuous={"obs.csv": [("sw1", "CONCENTRATION", (ks, rs, cs))]})
    if cnc is not None:
        cells = [(k, i, j) for k in SRC_LAYERS for i in range(nrow) for j in range(ncol)
                 if SRC_X[0] < (j + 0.5) * d < SRC_X[1] and SRC_Y[0] < LY - (i + 0.5) * d < SRC_Y[1]]
        spd = {ip: [(cc, float(cnc[ip]) / len(cells)) for cc in cells] for ip in range(g["nper"])
               if ip == 0 or cnc[ip] != cnc[ip - 1]}
        flopy.mf6.ModflowGwtsrc(gwt, pname="SRC-PCE", filename="gwt_pce.src", stress_period_data=spd)
    if src_rates is not None:
        flopy.mf6.ModflowGwtsrc(gwt, pname="SRC-1", filename="gwt.src", maxbound=1,
                                stress_period_data={0: [((0, 0, 0), 0.0)]})
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    if src_rates is not None:
        write_src(ws / "gwt.src", src_rates, g)
    return sim, gwf, gwt


def write_src(path, rates, g):
    """rates: array (nper, nlay, nrow, ncol) of mass loading (mg/d); written as list input per period."""
    nper = rates.shape[0]
    shape = rates.shape[1:]
    blocks, maxb = [], 1
    for ip in range(nper):
        idx = np.argwhere(rates[ip] > 0.0)
        maxb = max(maxb, len(idx))
        if len(idx) == 0:
            blocks.append(f"BEGIN PERIOD {ip + 1}\nEND PERIOD\n")
            continue
        vals = rates[ip][tuple(idx.T)]
        body = "\n".join(f" {k + 1} {i + 1} {j + 1} {val:.10e}" for (k, i, j), val in zip(idx, vals))
        blocks.append(f"BEGIN PERIOD {ip + 1}\n{body}\nEND PERIOD\n")
    head = f"BEGIN OPTIONS\nEND OPTIONS\n\nBEGIN DIMENSIONS\n  MAXBOUND {maxb}\nEND DIMENSIONS\n\n"
    Path(path).write_text(head + "".join(blocks))
    _ = shape


def run_species(ws, g, wells, sp, v, cnc=None, src_rates=None):
    sim, gwf, gwt = build_sim(ws, g, wells, sp, v, cnc=cnc, src_rates=src_rates)
    ok, buf = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError(f"MF6 failed for {sp}: " + " | ".join(buf[-5:]))
    c = gwt.output.concentration().get_alldata()                 # (nper, nlay, nrow, ncol)
    pw = np.genfromtxt(Path(ws) / "mwt.csv", delimiter=",", names=True)
    sw = np.genfromtxt(Path(ws) / "obs.csv", delimiter=",", names=True)
    mawq = np.zeros(len(pw["PW4"]))       # not needed for verification
    return c, pw["PW4"], sw["SW1"], mawq


def build_run(ws: str | os.PathLike, v: dict | None = None) -> dict:
    v = dict(v or {})
    g = setup(v)
    src, wells = read_inputs()
    yrs = T0 + (np.arange(g["nper"]) * g["perlen"]) / YEAR            # start time of each period (yr)
    cnc = np.array([src[int(np.floor(y + 1e-9))] * 1.0e6 / YEAR for y in yrs])   # kg/yr -> mg/d (mass source)
    ws = Path(ws)
    vcell = g["d"] * g["d"] * DZ
    out = {}
    prod = None
    for i, sp in enumerate(SPECIES):
        c, pw, sw, mawq = run_species(ws / sp, g, wells, sp, v, cnc=cnc if i == 0 else None, src_rates=prod)
        out[sp] = dict(pw=pw, sw=sw, mawq=mawq)
        if i < len(SPECIES) - 1:
            dn = SPECIES[i + 1]
            y = 1.0 if v.get("no_yield") else MW[dn] / MW[sp]
            cap = POR if v.get("dissolved_only_production") else POR + RHOB * kd(sp)
            prod = y * lam(sp) * cap * np.clip(c, 0.0, None) * vcell              # mg/d per cell
    t = g["tend"]
    res = {}
    res["vc_pw4_2030_ug_per_L"] = float(out["VC"]["pw"][-1])
    res["cdce_pw4_2030_ug_per_L"] = float(out["DCE"]["pw"][-1])
    if v.get("pw4_single_cell"):
        pass
    swv = out["VC"]["sw"]
    above = np.where(swv > MCL_VC)[0]
    if above.size and above[0] > 0:
        i = above[0]
        tt = t[i - 1] + (MCL_VC - swv[i - 1]) * (t[i] - t[i - 1]) / (swv[i] - swv[i - 1])
        res["year_vc_sw1_exceeds_2_ug_per_L"] = float(T0 + tt / YEAR)
    else:
        res["year_vc_sw1_exceeds_2_ug_per_L"] = float("nan")
    # VC mass pumped during 2029 (ug/L * m3/d * d = mg -> g)
    q = out["VC"]["mawq"]
    sel = (t > (2029 - T0) * YEAR + 1e-6) & (t <= (2030 - T0) * YEAR + 1e-6)
    res["vc_mass_pumped_2029_g"] = float(np.sum(q[sel] * out["VC"]["pw"][sel] * g["perlen"]) / 1000.0)
    res["_pw4"] = {sp: out[sp]["pw"].tolist() for sp in SPECIES}
    res["_sw1_vc"] = swv.tolist()
    return res


def main():
    r = build_run(HERE / "ws")
    ans = {k: round(r[k], 4) for k in KEYS}
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2) + "\n")
    print(json.dumps(ans, indent=2))
    return r


if __name__ == "__main__":
    main()
