"""MSU02 reference: chromium concentration at irrigation well IW-2 after 10 years over the 20 parameter sets.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
Model units: feet, days; concentration in mg/L (any mass/volume unit works because rho_b*Kd is made dimensionless).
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
INP = HERE.parents[1] / "inputs" / "MSU02"

LX, LY, D0, B = 3000.0, 1500.0, 25.0, 60.0
H_W, H_E = 100.0, 94.0
Q_GPM = 25.0
GPM_TO_CFD = 0.133680556 * 1440.0          # 1 gal = 0.13368 ft3 ; 1440 min/d -> 192.5 ft3/d per gpm
RHOB_LB_FT3 = 106.0
RHOB_G_CM3 = RHOB_LB_FT3 * 453.59237 / 28316.846592   # 1.698 g/cm3
C_SRC = 12.0                                # mg/L held in the source cells
SRC_X, SRC_Y = (300.0, 400.0), (300.0, 1200.0)        # columns 13-16, rows 13-48
WELL_XY = (1787.5, 737.5)                   # column 72, row 31
YEAR = 365.25
T_END, NSTP = 10.0 * YEAR, 120
LIMIT = 0.05


def read_ensemble(path=INP / "ensemble.csv"):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 20, len(rows)          # the request says 20 sets
    return [dict(k=float(r["K_ft_per_d"]), n=float(r["porosity"]), al=float(r["alpha_L_ft"]), kd=float(r["Kd_mL_per_g"]))
            for r in rows]


def simulate(p: dict, *, refine: int = 1, nstp_mult: int = 1, sorption: bool = True, rhob: float = RHOB_G_CM3,
             q_cfd: float | None = None, scheme: str = "TVD", keep: str | None = None,
             series: bool = False, check_1d: bool = False, xt3d_off: bool = False):
    """Concentration (mg/L) in the well cell at the end of year 10."""
    d = D0 / refine
    nrow, ncol = int(LY / d), int(LX / d)
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    ws = Path(keep) if keep else Path(tempfile.mkdtemp(prefix="msu02_"))
    sim = flopy.mf6.MFSimulation(sim_name="msu02", sim_ws=str(ws), exe_name=MF6)
    nstp = NSTP * nstp_mult
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(T_END, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_f = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=[1e-6, "STRICT"],
                                 linear_acceleration="CG", outer_maximum=100, inner_maximum=500, filename="gwf.ims")
    sim.register_ims_package(ims_f, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, length_units="FEET", nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=B, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=p["k"], save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=96.0)
    chd = [((0, i, 0), H_W) for i in range(nrow)] + [((0, i, ncol - 1), H_E) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    iw, jw = int(np.argmin(np.abs(yc - WELL_XY[1]))), int(np.argmin(np.abs(xc - WELL_XY[0])))
    q = Q_GPM * GPM_TO_CFD if q_cfd is None else q_cfd
    if not check_1d:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, iw, jw), -q)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_t = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-5, "STRICT"],
                                 linear_acceleration="BICGSTAB", outer_maximum=100, inner_maximum=500, filename="gwt.ims")
    sim.register_ims_package(ims_t, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, length_units="FEET", nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=B, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=0.1 * p["al"], diffc=0.0, xt3d_off=xt3d_off or None)
    if sorption:
        flopy.mf6.ModflowGwtmst(gwt, porosity=p["n"], sorption="LINEAR", bulk_density=rhob, distcoef=p["kd"])
    else:   # keyword left out: MF6 only warns, bulk density and Kd are ignored
        flopy.mf6.ModflowGwtmst(gwt, porosity=p["n"], bulk_density=rhob, distcoef=p["kd"])
    src_i = np.where((yc > SRC_Y[0]) & (yc < SRC_Y[1]))[0]
    src_j = np.where((xc > SRC_X[0]) & (xc < SRC_X[1]))[0]
    if check_1d:      # source across the whole width, no well: 1-D column for the Ogata-Banks check (verify.py)
        src_i = np.arange(nrow)
    elif refine == 1:
        assert (nrow, ncol) == (60, 120) and (iw + 1, jw + 1) == (31, 72)
        assert [i + 1 for i in src_i] == list(range(13, 49)) and [j + 1 for j in src_j] == [13, 14, 15, 16]
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, int(i), int(j)), C_SRC) for i in src_i for j in src_j])
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    if series:
        flopy.mf6.ModflowUtlobs(gwt, digits=10, continuous={"well.csv": [("cw", "CONCENTRATION", (0, iw, jw))]})
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    c = flopy.utils.HeadFile(ws / "gwt.ucn", text="CONCENTRATION").get_data()
    # concentration of the cell that holds the well = concentration of the pumped water (the well cell is a strong sink).
    # On a refined grid the well sits in the fine cell nearest to its coordinates (shifted by at most half a fine cell).
    val = float(c[0][iw, jw])
    if series:
        val = np.genfromtxt(ws / "well.csv", delimiter=",", names=True)
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return val


def statistics(c: np.ndarray) -> dict:
    c = np.asarray(c, float)
    return {"c_mean_mgL": float(c.mean()), "c_p50_mgL": float(np.percentile(c, 50)),
            "c_p90_mgL": float(np.percentile(c, 90)), "prob_exceed": float((c > LIMIT).sum() / len(c))}


def run_ensemble(**kw) -> np.ndarray:
    return np.array([simulate(p, **kw) for p in read_ensemble()])


if __name__ == "__main__":
    t0 = time.time()
    c = run_ensemble()
    ans = statistics(c)
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    (HERE / "ensemble_results.json").write_text(json.dumps({"c_mgL": [round(float(x), 6) for x in c]}))
    print(json.dumps(ans, indent=1))
    print(np.round(np.sort(c), 4))
    print("runtime_s", round(time.time() - t0, 1))
