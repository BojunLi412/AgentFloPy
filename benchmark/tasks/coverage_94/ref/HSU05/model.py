"""HSU05 reference: cooling of the aquifer downstream of the Linden school borehole heat exchanger field.
Temperature change at the brewery well, time to 0.5 K cooling, energy deficit in the school parcel, and scaled
sensitivities (+1 % forward difference) to five parameters.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Model units: metres, days, joules, degrees C. The hydraulic gradient (0.003) is the value the solver has to ask for.
"""
from __future__ import annotations

import csv
import json
import shutil
import tempfile
import time
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "HSU05"

GRADIENT = 0.003                      # the clarification answer
BASE = dict(hk=2.0e-4 * 86400.0,      # m/d
            lam=2.3,                  # bulk thermal conductivity of the saturated sand, W/m/K
            cvol=2.7e6,               # bulk volumetric heat capacity of the saturated sand, J/m3/K
            n=0.28, al=1.0)
PARS = ["hk", "lam", "cvol", "n", "al"]
AT_RATIO = 0.1                        # transverse = 0.1 x longitudinal dispersivity
RHO_W, CP_W, LAM_W, RHO_S = 1000.0, 4180.0, 0.6, 2650.0
T0 = 11.0
LX, LY, D0, B = 400.0, 200.0, 4.0, 30.0
BHE_X = [102.0, 110.0, 118.0, 126.0]
BHE_Y = [86.0, 94.0, 102.0, 110.0]
WELL_XY = (186.0, 98.0)               # column 47, row 26
PARCEL = (80.0, 188.0, 48.0, 148.0)   # xmin, xmax, ymin, ymax
NYEARS, STEPS_PER_MONTH = 10, 3
DT_LIMIT = 0.5                        # K of cooling


def read_load():
    with open(INP / "heat_load.csv") as f:
        return [(r["month"], int(r["days"]), float(r["heat_extracted_kWh"])) for r in csv.DictReader(f)]


def simulate(par: dict, *, gradient: float = GRADIENT, refine: int = 1, step_mult: int = 1, mode: str = "bulk",
             sign: float = -1.0, absolute: bool = False, chd_aux: bool = True, kwh_to_j: float = 3.6e6,
             w_to_jd: float = 86400.0, scheme: str = "TVD", annual_mean: bool = False, xt3d_off: bool = False,
             keep: str | None = None) -> dict:
    d = D0 / refine
    nrow, ncol = int(round(LY / d)), int(round(LX / d))
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    load = read_load()
    assert len(load) == 12 and sum(x[1] for x in load) == 365
    ws = Path(keep) if keep else Path(tempfile.mkdtemp(prefix="hsu05_"))
    sim = flopy.mf6.MFSimulation(sim_name="hsu05", sim_ws=str(ws), exe_name=MF6)
    perioddata = [(float(days), STEPS_PER_MONTH * step_mult, 1.0) for _ in range(NYEARS) for (_, days, _) in load]
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(perioddata), perioddata=perioddata)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=[1e-8, "STRICT"],
                               linear_acceleration="CG", outer_maximum=100, inner_maximum=500, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=0.0, botm=-B)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=par["hk"], save_specific_discharge=True)
    h_w = 50.0
    h_e = h_w - gradient * (LX - D0)          # 1.188 m between the centres of the first and last 4 m column
    flopy.mf6.ModflowGwfic(gwf, strt=h_w)
    tin = T0 if absolute else 0.0             # the model carries the temperature change unless absolute=True
    # fixed heads on the 4 m wide edge columns of the requested grid (all fine columns inside them when refined)
    jw = np.where(xc < D0)[0]
    je = np.where(xc > LX - D0)[0]
    chd = []
    for i in range(nrow):
        for j in jw:
            chd.append(((0, i, int(j)), h_w - gradient * (xc[j] - D0 / 2), tin))
        for j in je:
            chd.append(((0, i, int(j)), h_w - gradient * (xc[j] - D0 / 2), tin))
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["TEMPERATURE"], stress_period_data=chd, pname="CHD")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    ime = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=[1e-4, "STRICT"],
                               linear_acceleration="BICGSTAB", outer_maximum=100, inner_maximum=500, filename="gwe.ims")
    sim.register_ims_package(ime, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=0.0, botm=-B)
    flopy.mf6.ModflowGweic(gwe, strt=tin)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    n = par["n"]
    if mode == "bulk":       # MF6 wants solid-phase values: bulk = n*water + (1-n)*solid
        kts = (par["lam"] - n * LAM_W) / (1.0 - n)
        cps = (par["cvol"] - n * RHO_W * CP_W) / ((1.0 - n) * RHO_S)
    elif mode == "naive":    # bulk values typed in as the solid values
        kts = par["lam"]
        cps = par["cvol"] / RHO_S
    elif mode == "fixed_solid":   # solid values computed once from the base porosity (porosity perturbed alone)
        n0 = BASE["n"]
        kts = (par["lam"] - n0 * LAM_W) / (1.0 - n0)
        cps = (par["cvol"] - n0 * RHO_W * CP_W) / ((1.0 - n0) * RHO_S)
    flopy.mf6.ModflowGwecnd(gwe, alh=par["al"], ath1=AT_RATIO * par["al"], ktw=LAM_W * w_to_jd, kts=kts * w_to_jd,
                            xt3d_off=xt3d_off or None)
    flopy.mf6.ModflowGweest(gwe, porosity=n, heat_capacity_water=CP_W, density_water=RHO_W, heat_capacity_solid=cps,
                            density_solid=RHO_S)
    if chd_aux:
        flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", "TEMPERATURE")])
    else:
        flopy.mf6.ModflowGwessm(gwe)
    # borehole heat exchangers: energy loading split evenly over the 16 boreholes (and over the fine cells of a 4 m cell)
    cells = []
    for bx in BHE_X:
        for by in BHE_Y:
            jj = np.where(np.abs(xc - bx) < D0 / 2)[0]
            ii = np.where(np.abs(yc - by) < D0 / 2)[0]
            cells.append([(0, int(i), int(j)) for i in ii for j in jj])
    if refine == 1:
        assert len(cells) == 16 and all(len(c) == 1 for c in cells)
        assert sorted({c[0][2] + 1 for c in cells}) == [26, 28, 30, 32] and sorted({c[0][1] + 1 for c in cells}) == [23, 25, 27, 29]
    spd = {}
    ann = sum(e for _, _, e in load) / 365.0
    for iper in range(len(perioddata)):
        _, days, kwh = load[iper % 12]
        rate_field = (ann if annual_mean else kwh / days) * kwh_to_j      # J/d taken from the ground by the whole field
        spd[iper] = [(c, sign * rate_field / 16.0 / len(cl)) for cl in cells for c in cl]
    flopy.mf6.ModflowGweesl(gwe, stress_period_data=spd, maxbound=sum(len(c) for c in cells))
    iw = np.where(np.abs(yc - WELL_XY[1]) < D0 / 2)[0]
    jwl = np.where(np.abs(xc - WELL_XY[0]) < D0 / 2)[0]
    if refine == 1:
        assert (iw[0] + 1, jwl[0] + 1) == (26, 47)
    obs = [(f"t_{i}_{j}", "TEMPERATURE", (0, int(i), int(j))) for i in iw for j in jwl]
    flopy.mf6.ModflowUtlobs(gwe, digits=12, continuous={"well.csv": obs})
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", budget_filerecord="gwe.cbc",
                           saverecord=[("TEMPERATURE", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    a = np.genfromtxt(ws / "well.csv", delimiter=",", names=True)
    t = np.concatenate([[0.0], a["time"]])
    dT = np.concatenate([[0.0], np.mean([a[nm] for nm in a.dtype.names[1:]], axis=0) - tin])
    t_mar = (NYEARS - 1) * 365.0 + sum(x[1] for x in load[:6])        # end of March of year 10
    k = int(np.argmin(np.abs(t - t_mar)))
    assert abs(t[k] - t_mar) < 1e-6
    cool = -dT
    idx = np.where(cool >= DT_LIMIT)[0]
    if len(idx):
        i = idx[0]
        t_half = t[i - 1] + (DT_LIMIT - cool[i - 1]) / (cool[i] - cool[i - 1]) * (t[i] - t[i - 1])
    else:
        t_half = float("nan")
    T = flopy.utils.HeadFile(ws / "gwe.ucn", text="TEMPERATURE").get_data()[0] - tin
    X, Y = np.meshgrid(xc, yc)
    inp = (X > PARCEL[0]) & (X < PARCEL[1]) & (Y > PARCEL[2]) & (Y < PARCEL[3])
    if refine == 1:
        assert inp.sum() == 27 * 25
    e_def = float((-T[inp]).sum() * par["cvol"] * d * d * B / 1e9)          # GJ, positive = energy missing
    e_all = float((-T).sum() * par["cvol"] * d * d * B / 1e9)
    out = dict(dT_mar=float(dT[k]), dT_end=float(dT[-1]), t_half=float(t_half), e_def=e_def, e_all=e_all,
               dT_min_field=float(T.min()), dT_max=float(T.max()), dT_min_y10=float(dT[t > (NYEARS - 1) * 365.0].min()))
    if keep:
        out["t"], out["dT"] = t, dT
    else:
        shutil.rmtree(ws, ignore_errors=True)
    return out


def sensitivities(frac: float = 0.01, **kw) -> dict:
    mode = kw.pop("pert_mode", None)
    base = simulate(BASE, **kw)
    res = {"base": base}
    for p in PARS:
        par = dict(BASE); par[p] = BASE[p] * (1.0 + frac)
        kw2 = dict(kw)
        if mode and p == "n":
            kw2["mode"] = mode
        r = simulate(par, **kw2)
        res[p] = {k: (r[k] - base[k]) / frac for k in ("dT_mar", "t_half", "e_def")}
    return res


def answer_from(res: dict) -> dict:
    b = res["base"]
    return {
        "dT_well_K": b["dT_mar"],
        "t_half_kelvin_d": b["t_half"],
        "energy_deficit_GJ": b["e_def"],
        "css_dT_hk_K": res["hk"]["dT_mar"],
        "css_dT_lambda_K": res["lam"]["dT_mar"],
        "css_thalf_heatcap_d": res["cvol"]["t_half"],
        "css_dT_porosity_K": res["n"]["dT_mar"],
        "css_energy_hk_GJ": res["hk"]["e_def"],
    }


if __name__ == "__main__":
    t0 = time.time()
    res = sensitivities()
    ans = answer_from(res)
    if abs(ans["css_dT_porosity_K"]) < 1e-6:
        ans["css_dT_porosity_K"] = 0.0
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    print(json.dumps(ans, indent=1))
    print({p: {k: round(v, 4) for k, v in res[p].items()} for p in PARS})
    print("base", {k: round(v, 4) for k, v in res["base"].items()})
    print("runtime_s", round(time.time() - t0, 1))
