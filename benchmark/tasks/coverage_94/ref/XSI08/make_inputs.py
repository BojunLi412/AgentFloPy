"""XSI08 inputs: the delivered MF6 model of the West Shore cross-section (tasks/coverage_94/inputs/XSI08/model/) and the
barrier data sheet (barrier.csv).

Run:  python make_inputs.py

How the delivered model is made
  1. A variable-density history run 1985-2025 (GWF + BUY + GWT) from a fresh aquifer gives the TDS distribution
     of 1 January 2025.
  2. The delivered model is the utility's constant-density forecast model: the same grid, properties and
     boundaries WITHOUT the Buoyancy package (and without a DENSITY column on the ocean boundary), with the 2025
     TDS distribution as initial condition, one stress period 2025-2050 and adaptive time stepping (ATS).
Units of the model: feet, days, TDS in mg/L.
"""
import json
import shutil
import sys
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "inputs" / "XSI08"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

NCOL, DX, WIDTH = 90, 100.0, 1000.0          # x = 0 at the ocean outcrop, 9,000 ft long, strip 1,000 ft wide
NLAY, DZ, TOP = 20, 5.0, -120.0              # -120 to -220 ft
K_UP, K_LOW, Z_UNIT = 30.0, 60.0, -180.0    # ft/d
K_LENS = 4.0                                 # silt lens in the upper unit, x 3,000-4,400 ft, -140 to -160 ft
POR = 0.25
AL, ATH, ATV = 30.0, 3.0, 1.5                # ft
TDS_SEA, TDS_NATIVE = 35000.0, 400.0         # mg/L
H_INLAND = 2.0                               # ft msl
Q_PROD = 6000.0                             # ft3/d in total (per 1,000 ft of coast)
J_PROD = 60                                  # zero-based column of the production wells (x = 6,050 ft)
PROD_LAYS = range(10, 20)                    # -170 to -220 ft
YEAR = 365.25
ATS = dict(dt0=1.0, dtmin=1.0e-3, dtmax=30.4375, dtadj=2.0, dtfailadj=5.0)


def k_field():
    zc = TOP - DZ * (np.arange(NLAY) + 0.5)
    xc = (np.arange(NCOL) + 0.5) * DX
    k = np.where(zc[:, None] > Z_UNIT, K_UP, K_LOW) * np.ones((NLAY, NCOL))
    lens = (zc[:, None] < -140.0) & (zc[:, None] > -160.0) & (xc[None, :] > 3000.0) & (xc[None, :] < 4400.0)
    k[lens] = K_LENS
    return k.reshape(NLAY, 1, NCOL), zc, xc


def build(ws, years, c0, density, nper_ats=True, name="westshore"):
    k, zc, xc = k_field()
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(years * YEAR, 1, 1.0)], time_units="days",
                          ats_perioddata=[(0, ATS["dt0"], ATS["dtmin"], ATS["dtmax"], ATS["dtadj"], ATS["dtfailadj"])])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_f = flopy.mf6.ModflowIms(sim, filename="gwf.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                 inner_maximum=300, outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=[1e-4, "strict"])
    sim.register_ims_package(ims_f, ["gwf"])
    botm = [TOP - DZ * (i + 1) for i in range(NLAY)]
    disk = dict(nlay=NLAY, nrow=1, ncol=NCOL, delr=DX, delc=WIDTH, top=TOP, botm=botm, length_units="feet")
    flopy.mf6.ModflowGwfdis(gwf, **disk)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k / 10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    if density:
        flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, packagedata=[(0, 25.0 / TDS_SEA, 0.0, "gwt", "TDS")])
    # ocean outcrop: column 1, all layers
    ghb = []
    for lay in range(NLAY):
        cond = float(k[lay, 0, 0]) * DZ * WIDTH / (DX / 2.0)
        ghb.append(((lay, 0, 0), 0.0, cond, TDS_SEA) + ((1025.0,) if density else ()))
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, auxiliary=["TDS", "DENSITY"] if density else ["TDS"], pname="OCEAN")
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((lay, 0, NCOL - 1), H_INLAND, TDS_NATIVE) for lay in range(NLAY)],
                            auxiliary=["TDS"], pname="INLAND")
    kb = np.array([float(k[lay, 0, J_PROD]) for lay in PROD_LAYS])
    wel = [((lay, 0, J_PROD), -Q_PROD * kb[i] / kb.sum()) for i, lay in enumerate(PROD_LAYS)]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, pname="WELLS")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc", saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_t = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                 inner_maximum=300, outer_dvclose=1e-3, inner_dvclose=1e-4, rcloserecord=[1e-3, "strict"],
                                 under_relaxation="DBD", under_relaxation_theta=0.7, under_relaxation_kappa=0.1,
                                 under_relaxation_gamma=0.2, under_relaxation_momentum=0.0)
    sim.register_ims_package(ims_t, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **disk)
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, alv=AL, ath1=ATH, ath2=ATV, atv=ATV, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("OCEAN", "AUX", "TDS"), ("INLAND", "AUX", "TDS")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt", filename="westshore.gwfgwt")
    return sim, xc


def toe(cb, xc):
    thr = 0.5 * TDS_SEA
    for j in range(len(xc) - 1, 0, -1):
        if cb[j] < thr <= cb[j - 1]:
            return float(xc[j - 1] + (thr - cb[j - 1]) / (cb[j] - cb[j - 1]) * (xc[j] - xc[j - 1]))
    return float("nan")


def main(explore=False):
    tmp = HERE / "_history"
    sim, xc = build(tmp, 40.0, TDS_NATIVE, density=True)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    c25 = flopy.utils.HeadFile(str(tmp / "gwt.ucn"), text="CONCENTRATION").get_data()
    h25 = flopy.utils.HeadFile(str(tmp / "gwf.hds")).get_data()
    info = {"toe_2025_ft": toe(c25[-1, 0], xc), "head_at_wells_ft": float(h25[10, 0, J_PROD]), "head_range": [float(h25.min()), float(h25.max())],
            "tds_wells_2025": float(c25[10:20, 0, J_PROD].mean())}
    print(info)
    if explore:
        # no-barrier forecast with density for orientation
        sim2, _ = build(HERE / "_fc", 25.0, c25, density=True)
        sim2.write_simulation(silent=True); sim2.run_simulation(silent=True)
        c50 = flopy.utils.HeadFile(str(HERE / "_fc" / "gwt.ucn"), text="CONCENTRATION").get_data()
        print("no-barrier toe 2050", toe(c50[-1, 0], xc), "tds wells 2050", float(c50[10:20, 0, J_PROD].mean()))
        shutil.rmtree(HERE / "_fc", ignore_errors=True)
    shutil.rmtree(tmp, ignore_errors=True)
    if explore:
        return
    ws = OUT / "model"
    if ws.exists():
        shutil.rmtree(ws)
    c_ic = np.round(c25, 1)
    sim, _ = build(ws, 25.0, c_ic, density=False)
    sim.write_simulation(silent=True)
    (OUT / "barrier.csv").write_text(
        "item,value,unit\n"
        "barrier_line_x,3350,ft from the ocean outcrop\n"
        "injection_start,2028-01-01,date\n"
        "injected_water_tds,700,mg/L\n"
        "screen_top,-120,ft msl\n"
        "screen_bottom,-220,ft msl\n"
        "maximum_plant_capacity,150,acre-ft per year per 1000 ft of coast\n")
    (HERE / "inputs_info.json").write_text(json.dumps(info, indent=1))
    size = sum(p.stat().st_size for p in OUT.rglob("*") if p.is_file())
    print("inputs size MB", round(size / 1e6, 3), sorted(p.name for p in ws.iterdir()))


if __name__ == "__main__":
    main(explore="explore" in sys.argv)
