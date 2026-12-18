"""HSU03 reference: chloride from the Aldermoor landfill at compliance piezometer CP-2 (vertical cross-section).
Arrival time of 250 mg/L, concentration after 30 years, their sensitivities per log10 cycle of five parameters and
the first-order standard deviations for the stated covariance of the log10 parameters.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Model units: metres, days, mg/L (= g/m3).
"""
from __future__ import annotations

import json
import shutil
import tempfile
import time
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent

YEAR = 365.25
CMS = 864.0                                   # 1 cm/s = 864 m/d
BASE = dict(k_sand=1.0e-2 * CMS, n=0.30, al=3.0, atv=0.10, leach=180.0)   # leach: infiltration through the landfill, mm/yr
PARS = ["k_sand", "n", "al", "atv", "leach"]
K_SILT = 2.0e-5 * CMS
K_GRAVEL = 3.0e-2 * CMS
ANISO = 10.0                                  # Kh / Kv, all units
ATH = 0.3                                     # horizontal transverse dispersivity (not active in a one-row section)
DIFFC = 1.0e-9 * 86400.0                      # m2/d
LX, DX0, DZ0, ZTOP = 600.0, 5.0, 1.0, 30.0
H_LEFT, H_RIGHT = 31.5, 30.0
RCH = 0.250 / YEAR
LANDFILL_X = (60.0, 140.0)
C_LEACH, C_BACK = 3000.0, 40.0
SILT_X, SILT_Z = (100.0, 400.0), (14.0, 18.0)
SAND_BOTTOM = 14.0                            # upper sand above 14 m (outside the silt lens down to 14 m)
CP_X, CP_Z = 452.5, 20.5                      # column 91, layer 10 (elevation 20-21 m)
T_END, DT0 = 30.0 * YEAR, YEAR / 36.0         # 36 steps per year (10.146 d)
C_LIMIT = 250.0
# covariance of the log10 parameters: standard deviations and the two non-zero correlations
SD = dict(k_sand=0.15, n=0.04, al=0.20, atv=0.30, leach=0.10)
CORR = {("k_sand", "n"): 0.4, ("al", "atv"): 0.7}


def covariance():
    c = np.diag([SD[p] ** 2 for p in PARS])
    for (a, b), r in CORR.items():
        i, j = PARS.index(a), PARS.index(b)
        c[i, j] = c[j, i] = r * SD[a] * SD[b]
    return c


def simulate(par: dict, *, refine: int = 1, refz: int = 1, dt_div: int = 1, scheme: str = "TVD", dsp_mode: str = "mf6",
             inlet: str = "flux", chd_conc: bool = True, rch_back: bool = True, xt3d_off: bool = False,
             keep: str | None = None) -> dict:
    dx, dz = DX0 / refine, DZ0 / refine / refz
    ncol, nlay = int(round(LX / dx)), int(round(ZTOP / dz))
    xc = (np.arange(ncol) + 0.5) * dx
    zc = ZTOP - (np.arange(nlay) + 0.5) * dz
    botm = ZTOP - (np.arange(nlay) + 1) * dz
    k = np.where(zc[:, None] > SAND_BOTTOM, par["k_sand"], K_GRAVEL) * np.ones((nlay, ncol))
    silt = ((zc[:, None] > SILT_Z[0]) & (zc[:, None] < SILT_Z[1])) & ((xc[None, :] > SILT_X[0]) & (xc[None, :] < SILT_X[1]))
    k[silt] = K_SILT
    if refine == 1 and refz == 1:
        assert (nlay, ncol) == (30, 120) and silt.sum() == 4 * 60 and np.where(silt.any(0))[0][[0, -1]].tolist() == [20, 79]
        assert np.where(silt.any(1))[0].tolist() == [12, 13, 14, 15]
    k = k.reshape(nlay, 1, ncol)
    ws = Path(keep) if keep else Path(tempfile.mkdtemp(prefix="hsu03_"))
    sim = flopy.mf6.MFSimulation(sim_name="hsu03", sim_ws=str(ws), exe_name=MF6)
    nstp = int(round(T_END / DT0)) * dt_div
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(T_END, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=[1e-8, "STRICT"],
                               linear_acceleration="BICGSTAB", outer_maximum=100, inner_maximum=500, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=ZTOP, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k / ANISO, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=H_LEFT)
    cb = C_BACK if chd_conc else 0.0
    chd = [((l, 0, 0), H_LEFT, cb) for l in range(nlay)] + [((l, 0, ncol - 1), H_RIGHT, cb) for l in range(nlay)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONCENTRATION"], stress_period_data=chd, pname="CHD")
    lf = (xc > LANDFILL_X[0]) & (xc < LANDFILL_X[1])
    if refine == 1:
        assert np.where(lf)[0][[0, -1]].tolist() == [12, 27]
    crb = C_BACK if rch_back else 0.0
    if inlet == "flux":
        rch = [((0, 0, j), par["leach"] / 1000.0 / YEAR if lf[j] else RCH, C_LEACH if lf[j] else crb) for j in range(ncol)]
    else:   # first-type source: leachate concentration fixed in the top cells under the landfill
        rch = [((0, 0, j), par["leach"] / 1000.0 / YEAR if lf[j] else RCH, crb) for j in range(ncol)]
    flopy.mf6.ModflowGwfrch(gwf, auxiliary=["CONCENTRATION"], stress_period_data=rch, pname="RCH")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imt = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=[1e-8, "STRICT"],
                               linear_acceleration="BICGSTAB", outer_maximum=100, inner_maximum=500, filename="gwt.ims")
    sim.register_ims_package(imt, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=ZTOP, botm=botm)
    flopy.mf6.ModflowGwtic(gwt, strt=C_BACK)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    if dsp_mode == "mf6":      # vertical spreading of horizontally flowing water is ATH2 in MF6
        flopy.mf6.ModflowGwtdsp(gwt, alh=par["al"], alv=par["al"], ath1=ATH, ath2=par["atv"], atv=par["atv"], diffc=DIFFC,
                                xt3d_off=xt3d_off or None)
    elif dsp_mode == "mt3d":   # MT3D habit: horizontal transverse -> ATH1, vertical transverse -> ATV; ATH2 defaults to ATH1
        flopy.mf6.ModflowGwtdsp(gwt, alh=par["al"], ath1=ATH, atv=par["atv"], diffc=DIFFC)
    flopy.mf6.ModflowGwtmst(gwt, porosity=par["n"])
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD", "AUX", "CONCENTRATION"), ("RCH", "AUX", "CONCENTRATION")])
    if inlet != "flux":
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, 0, int(j)), C_LEACH) for j in np.where(lf)[0]])
    jc = int(np.argmin(np.abs(xc - CP_X)))
    # CP-2: the 5 m x 2 m cell of the requested grid centred on (452.5 m, 21 m); mean of the fine cells when refined
    jj = np.where(np.abs(xc - CP_X) < DX0 / 2)[0]
    ll = np.where(np.abs(zc - CP_Z) < DZ0 / 2)[0]
    if refine == 1 and refz == 1:
        assert jj.tolist() == [90] and ll.tolist() == [9]
    obs = [(f"c_{l}_{j}", "CONCENTRATION", (int(l), 0, int(j))) for l in ll for j in jj]
    flopy.mf6.ModflowUtlobs(gwt, digits=12, continuous={"cp2.csv": obs})
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    a = np.genfromtxt(ws / "cp2.csv", delimiter=",", names=True)
    t = np.concatenate([[0.0], a["time"]])
    c = np.concatenate([[C_BACK], np.mean([a[n] for n in a.dtype.names[1:]], axis=0)])
    above = np.where(c >= C_LIMIT)[0]
    if len(above):
        i = above[0]
        t250 = t[i - 1] + (C_LIMIT - c[i - 1]) / (c[i] - c[i - 1]) * (t[i] - t[i - 1])
    else:
        t250 = float("nan")
    out = dict(t250=float(t250), c30=float(c[-1]), cmax=float(c.max()), t=t, c=c)
    if keep:
        cb_ = flopy.utils.CellBudgetFile(ws / "gwt.cbc")
        out["budget_names"] = [n.decode().strip() for n in cb_.get_unique_record_names()]
        cb_.close()
    else:
        shutil.rmtree(ws, ignore_errors=True)
    return out


def sensitivities(factor: float = 1.02, **kw) -> dict:
    """s_i = [y(p_i * factor) - y(p)] / log10(factor): change of the prediction per log10 cycle of the parameter."""
    base = simulate(BASE, **kw)
    res = {"base": base}
    for p in PARS:
        par = dict(BASE); par[p] = BASE[p] * factor
        r = simulate(par, **kw)
        res[p] = dict(t250=(r["t250"] - base["t250"]) / np.log10(factor), c30=(r["c30"] - base["c30"]) / np.log10(factor))
    return res


def answer_from(res: dict, cov: np.ndarray | None = None) -> dict:
    cov = covariance() if cov is None else cov
    jt = np.array([res[p]["t250"] for p in PARS])
    jc = np.array([res[p]["c30"] for p in PARS])
    return {
        "t250_d": res["base"]["t250"],
        "c30_mgL": res["base"]["c30"],
        "s_t250_ksand_d": float(jt[0]),
        "s_t250_porosity_d": float(jt[1]),
        "s_c30_atv_mgL": float(jc[3]),
        "s_c30_leach_mgL": float(jc[4]),
        "sd_t250_d": float(np.sqrt(jt @ cov @ jt)),
        "sd_c30_mgL": float(np.sqrt(jc @ cov @ jc)),
    }


if __name__ == "__main__":
    t0 = time.time()
    res = sensitivities()
    ans = answer_from(res)
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    print(json.dumps(ans, indent=1))
    print({p: (round(res[p]["t250"], 2), round(res[p]["c30"], 3)) for p in PARS})
    print("cmax", res["base"]["cmax"], "runtime_s", round(time.time() - t0, 1))
