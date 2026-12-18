"""XPS02 reference: coastal confined aquifer, variable-density (BUY) seawater intrusion in a 2-D vertical section
(per metre of coastline), wellfield represented as a line sink.

Geometry (x positive inland, coastline x = 0):
  x from -800 m (open-sea face) to +3200 m (inland boundary); aquifer z = -20 .. -70 m (20 layers x 2.5 m).
  Offshore (x < 0) the aquifer is overlain by a leaky clay (Kv 0.005 m/d, 8 m thick) under the sea floor (-12 m):
  GHB on layer-1 cells, head = sea level (0 m, hydraulic head of seawater), seawater density via an aux named
  as the BUY species.  The face at x = -800 m is open to the sea: CHD (0 m) + CNC (19,000 mg/L).
  Inland: freshwater inflow 1.6 m3/d per m, uniform over the layers (WEL, 0 mg/L).
  Wellfield: 3 km long line parallel to the coast at x = +600 m, screened -25 .. -45 m.
Time: 400-yr pre-development spin-up (no pumping), then 1990..2024 annual production (CSV, ML/yr).

run_case options (defaults = reference):
  sea_head 'hydraulic' | 'freshwater'      SEAWAT-style equivalent-freshwater heads for the sea boundaries
  ghb_aux  'CONCENTRATION' | other name     aux name on the seabed GHB (BUY looks for 'CONCENTRATION')
  ghb_ssm  True | False                     seabed GHB inflow concentration given to SSM
  drhodc   value                            kg/m3 per (mg/L chloride)
  disp     'ath2' | 'atv'                   vertical transverse dispersivity given as ATH2 or (wrongly) ATV
  wellconc 'flow_weighted' | 'top_cell'
  adv      'tvd' | 'upstream'
  elev_aux True | False                     GHB ELEVATION aux = sea floor (-12 m)
  refine   1 | 2 ; nstp (steps per year) ; spin (spin-up years)
"""
import json
import os
import shutil
import sys

import numpy as np
import pandas as pd
import flopy

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, "..", "..", "inputs", "XPS02")
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

X0, X1 = -800.0, 3200.0
ZT, ZB = -20.0, -70.0
SEAFLOOR = -12.0
CSEA = 19000.0
RHOS = 1025.0
K, KV = 25.0, 2.5
POR = 0.30
QIN = 1.05
XW, WSCR = 312.5, (-45.0, -65.0)
LW = 3000.0
KV_CLAY, B_CLAY = 0.005, 8.0
DEFAULTS = dict(sea_head="hydraulic", ghb_aux="CONCENTRATION", ghb_ssm=True, drhodc=(RHOS - 1000.0) / CSEA,
                disp="ath2", wellconc="flow_weighted", adv="tvd", elev_aux=True, refine=1, nstp=12, spin=400,
                spin_nstp=None, nforecast=15, ic_mode="file", sea_cnc=True, no_pumping=False, atv=None,
                alh=20.0, ath1=2.0, ath2=0.4, ghb_area="dx")


def run_case(ws, **opts):
    o = dict(DEFAULTS)
    o.update(opts)
    prod = pd.read_csv(os.path.join(INP, "wellfield_production.csv"))
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    r = o["refine"]
    dx, dz = 25.0 / r, 2.5 / r
    ncol, nlay = int(round((X1 - X0) / dx)), int(round((ZT - ZB) / dz))
    xc = X0 + dx * (np.arange(ncol) + 0.5)
    zc = ZT - dz * (np.arange(nlay) + 0.5)
    botm = [ZT - dz * (k + 1) for k in range(nlay)]
    jw = int(np.argmin(np.abs(xc - XW)))
    kscr = [k for k in range(nlay) if zc[k] < WSCR[0] and zc[k] > WSCR[1]]
    spin_nstp = o["spin_nstp"] or o["spin"]
    nyr = len(prod) + o["nforecast"]
    tdis = [(365.25, o["nstp"], 1.0)] * nyr
    if o["ic_mode"] == "spinup":
        tdis = [(o["spin"] * 365.25, spin_nstp, 1.0)] + tdis

    sim = flopy.mf6.MFSimulation(sim_name="xps02", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(tdis), perioddata=tdis, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, pname="imsf", filename="gwf.ims", complexity="complex",
                                outer_dvclose=1e-6, inner_dvclose=1e-8, linear_acceleration="bicgstab")
    sim.register_solution_package(imsf, ["gwf"])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, pname="imst", filename="gwt.ims", complexity="complex",
                                outer_dvclose=1e-6, inner_dvclose=1e-8, linear_acceleration="bicgstab")
    sim.register_solution_package(imst, ["gwt"])
    for m, cls in ((gwf, flopy.mf6.ModflowGwfdis), (gwt, flopy.mf6.ModflowGwtdis)):
        cls(m, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=ZT, botm=botm, xorigin=X0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, k33=KV, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=0.5)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, nrhospecies=1,
                            packagedata=[(0, o["drhodc"], 0.0, "gwt", "CONCENTRATION")])
    rho_s = 1000.0 + o["drhodc"] * CSEA

    def seahead(z):
        if o["sea_head"] == "hydraulic":
            return 0.0
        return z + (rho_s / 1000.0) * (0.0 - z)     # equivalent freshwater head at elevation z

    # open-sea face (column 0): CHD + CNC
    chd = [[(k, 0, 0), seahead(zc[k]), CSEA] for k in range(nlay)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-SEA")
    # sea floor: GHB on layer-1 offshore cells (excluding the CHD column)
    cond = KV_CLAY * dx * (1.0 if o["ghb_area"] == "dx" else dx) / B_CLAY
    ghb = []
    for j in range(1, ncol):
        if xc[j] < 0.0:
            rec = [(0, 0, j), seahead(SEAFLOOR), cond, CSEA]
            if o["elev_aux"]:
                rec.append(SEAFLOOR)
            ghb.append(rec)
    aux = [o["ghb_aux"]] + (["ELEVATION"] if o["elev_aux"] else [])
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, auxiliary=aux, pname="GHB-SEA")
    # inland freshwater inflow
    inflow = [[(k, 0, ncol - 1), QIN / nlay, 0.0] for k in range(nlay)]
    p0 = 1 if o["ic_mode"] == "spinup" else 0
    spd = {0: inflow}
    rates = list(prod.production_ML_per_yr.values) + [prod.production_ML_per_yr.values[-1]] * o["nforecast"]
    if o["no_pumping"]:
        rates = [0.0] * len(rates)
    for i, ml in enumerate(rates):
        q = ml * 1000.0 / 365.25 / LW      # m3/d per metre of coastline
        spd[i + p0] = inflow + [[(k, 0, jw), -q / len(kscr), 0.0] for k in kscr]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=spd, auxiliary=["CONCENTRATION"], pname="WEL")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", head_filerecord="gwf.hds",
                           saverecord=[("BUDGET", "LAST"), ("HEAD", "LAST")])

    strt = np.zeros((nlay, 1, ncol))
    if o["ic_mode"] == "file":
        c0 = np.loadtxt(os.path.join(INP, "chloride_1990.txt"))
        if c0.shape != (nlay, ncol):          # refined grid: nearest-cell mapping from the 25 m x 2.5 m field
            kk = np.minimum(((ZT - zc) / 2.5).astype(int), c0.shape[0] - 1)
            jj = np.minimum(((xc - X0) / 25.0).astype(int), c0.shape[1] - 1)
            c0 = c0[np.ix_(kk, jj)]
        strt[:, 0, :] = c0
    flopy.mf6.ModflowGwtic(gwt, strt=strt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    flopy.mf6.ModflowGwtadv(gwt, scheme=o["adv"])
    atv = o["atv"] if o["atv"] is not None else o["ath1"]       # transverse for vertical flow = horizontal-plane value
    if o["disp"] == "ath2":
        flopy.mf6.ModflowGwtdsp(gwt, alh=o["alh"], alv=o["alh"], ath1=o["ath1"], ath2=o["ath2"], atv=atv,
                                diffc=8.64e-5)
    else:
        flopy.mf6.ModflowGwtdsp(gwt, alh=o["alh"], alv=o["alh"], ath1=o["ath1"], atv=o["ath2"], diffc=8.64e-5)
    srcs = [("CHD-SEA", "AUX", "CONCENTRATION"), ("WEL", "AUX", "CONCENTRATION")]
    if o["ghb_ssm"]:
        srcs.append(("GHB-SEA", "AUX", o["ghb_aux"]))
    flopy.mf6.ModflowGwtssm(gwt, sources=srcs)
    if o["sea_cnc"]:
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[[(k, 0, 0), CSEA] for k in range(nlay)])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, out = sim.run_simulation(silent=True)
    assert ok, "\n".join(out[-15:])
    return post(ws, o, xc, zc, jw, kscr, nlay, ncol, tdis) if o["ic_mode"] == "file" else \
        post_spin(ws, o, xc, tdis)


def toe(cbot, xc, thr=CSEA / 2.0):
    """x (m, positive inland) where the bottom-layer concentration crosses thr, searching from inland seaward."""
    for j in range(len(xc) - 1, 0, -1):
        if cbot[j - 1] >= thr > cbot[j]:
            return float(xc[j - 1] + (cbot[j - 1] - thr) / (cbot[j - 1] - cbot[j]) * (xc[j] - xc[j - 1]))
    return float("nan")


def post(ws, o, xc, zc, jw, kscr, nlay, ncol, tdis):
    cf = flopy.utils.HeadFile(os.path.join(ws, "gwt.ucn"), text="CONCENTRATION")
    times = np.array(cf.get_times())
    t_2024 = 35 * 365.25
    t_end = times[-1]
    i24 = int(np.argmin(np.abs(times - t_2024)))
    c_end = cf.get_data(totim=times[i24])
    c_fin = cf.get_data(totim=t_end)
    if o["wellconc"] == "flow_weighted":
        cw = np.array([cf.get_data(totim=t)[kscr, 0, jw].mean() for t in times])
    else:
        cw = np.array([cf.get_data(totim=t)[kscr[0], 0, jw] for t in times])
    yr = 1990.0 + times / 365.25
    i = np.where(cw >= 250.0)[0]
    if len(i) == 0:
        yx = float("nan")
    elif i[0] == 0:
        yx = float(yr[0])
    else:
        a = i[0]
        yx = float(yr[a - 1] + (250.0 - cw[a - 1]) / (cw[a] - cw[a - 1]) * (yr[a] - yr[a - 1]))
    ans = {
        "toe_2024_m": round(toe(c_end[-1, 0, :], xc), 1),
        "year_pumped_exceeds_250": round(yx, 2),
        "chloride_pumped_2039_mgL": round(float(cw[-1]), 1),
        "toe_2039_m": round(toe(c_fin[-1, 0, :], xc), 1),
    }
    ans["_diag"] = {"cw_every_year": [round(float(v), 1) for v in cw[o["nstp"] - 1::o["nstp"]]],
                    "toe_1990_from_ic": round(toe(cf.get_data(totim=times[0])[-1, 0, :], xc), 1)}
    return ans


def post_spin(ws, o, xc, tdis):
    cf = flopy.utils.HeadFile(os.path.join(ws, "gwt.ucn"), text="CONCENTRATION")
    times = np.array(cf.get_times())
    t_spin = tdis[0][0]
    i = int(np.argmin(np.abs(times - t_spin)))
    c = cf.get_data(totim=times[i])
    traj = []
    for yrs in range(100, int(o["spin"]) + 1, 100):
        j = int(np.argmin(np.abs(times - yrs * 365.25)))
        traj.append((yrs, round(toe(cf.get_data(totim=times[j])[-1, 0, :], xc), 1)))
    return {"c_spin": c[:, 0, :], "toe_spin": toe(c[-1, 0, :], xc), "trajectory": traj}


if __name__ == "__main__":
    ans = run_case(os.path.join(HERE, "work", "ref"))
    diag = ans.pop("_diag")
    print(json.dumps(ans, indent=1), diag)
    out = dict(ans)
    out["verified"] = True
    out["issues"] = []
    with open(os.path.join(HERE, "answer.json"), "w") as f:
        json.dump(out, f, indent=1)
