"""HSC04: writes the provided simulation (inputs/HSC04/model/) and plant_operation.csv.

Two district models of one confined sand-and-gravel aquifer, each with a flow (GWF) and a heat (GWE) model, delivered
in one simulation but NOT coupled: each model closes the shared edge with a general-head boundary (package `link`).
Westhaven (model names gwf_w, gwe_w): 30 rows x 40 columns; Eastfield (gwf_e, gwe_e): 30 rows x 36 columns; 25 m cells,
3 layers, metres and days. The delivered simulation is the calibration year 2024 (12 monthly steps).
Planted on purpose (existing_model_setting): the Eastfield heat model holds a constant-temperature package (CTP, 11 C)
on the cells of the shared edge. It was the upstream boundary of the stand-alone model and must go when the models are
coupled, otherwise no heat can enter Eastfield.
"""
import shutil
from pathlib import Path
import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
OUT = HERE.parent.parent / "inputs" / "HSC04"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NLAY, NROW, D = 3, 30, 25.0
NCW, NCE = 40, 36
TOP, BOTM = 30.0, [20.0, 12.0, 0.0]
POR, CPS, RHOS = 0.25, 800.0, 2650.0
KTW, KTS = 0.58 * 86400.0, 2.6 * 86400.0          # J/d/m/K
T_BG = 11.0
H_WEST, H_EAST, H_LINK = 36.0, 33.0, 34.42
MONTH = 365.0 / 12.0
# wells (layer, row, col) 0-based in their own model, m3/d
E1, I1 = (1, 14, 13), (1, 14, 29)                  # Westhaven: extraction, injection
BW = (1, 14, 11)                                   # Eastfield supply well
Q_PLANT, T_INJ, Q_BW = 30.0 * 24.0, 19.0, 20.0 * 24.0
IMS_F = dict(outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=[1e-6, "strict"], outer_maximum=100, inner_maximum=300,
             linear_acceleration="bicgstab")
IMS_E = dict(outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1.0, "strict"], outer_maximum=200, inner_maximum=300,
             linear_acceleration="bicgstab", under_relaxation="dbd", under_relaxation_theta=0.7, under_relaxation_kappa=0.1,
             under_relaxation_gamma=0.2, under_relaxation_momentum=0.0)


def kfields(refine=1):
    """heterogeneous K of the whole aquifer (both districts) on the 25 m grid; the two models get their halves."""
    from scipy.ndimage import gaussian_filter
    rng = np.random.default_rng(404)
    out = []
    for mean, sig, corr in ((12.0, 0.35, 3.0), (80.0, 0.30, 4.0), (6.0, 0.25, 3.0)):
        f = gaussian_filter(rng.standard_normal((NROW, NCW + NCE)), corr, mode="reflect")
        out.append(mean * np.exp(sig * (f - f.mean()) / f.std()))
    k = np.round(np.stack(out), 3)
    return np.repeat(np.repeat(k, refine, axis=1), refine, axis=2)


def write_model(ws):
    ws = Path(ws)
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    k = kfields()
    sim = flopy.mf6.MFSimulation(sim_name="districts", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", start_date_time="2024-01-01", nper=1, perioddata=[(365.0, 12, 1.0)])
    for tag, ncol, x0, ks in (("w", NCW, 0.0, k[:, :, :NCW]), ("e", NCE, NCW * D, k[:, :, NCW:])):
        gwf = flopy.mf6.ModflowGwf(sim, modelname=f"gwf_{tag}", save_flows=True)
        flopy.mf6.ModflowGwfdis(gwf, length_units="meters", nlay=NLAY, nrow=NROW, ncol=ncol, delr=D, delc=D, top=TOP, botm=BOTM, xorigin=x0)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=ks, k33=ks / 10.0, save_specific_discharge=True)
        flopy.mf6.ModflowGwfic(gwf, strt=34.5)
        if tag == "w":
            chd = [[(l, i, 0), H_WEST, T_BG] for l in range(NLAY) for i in range(NROW)]
            lnk = [[(l, i, ncol - 1), H_LINK, float(np.round(ks[l, i, ncol - 1] * (BOTM[l - 1] if l else TOP) / 12.5 * D - ks[l, i, ncol - 1] * BOTM[l] / 12.5 * D, 3)), T_BG]
                   for l in range(NLAY) for i in range(NROW)]
            wel = [[E1, -Q_PLANT, T_BG, "E1"], [I1, Q_PLANT, T_INJ, "I1"]]
        else:
            chd = [[(l, i, ncol - 1), H_EAST, T_BG] for l in range(NLAY) for i in range(NROW)]
            lnk = [[(l, i, 0), H_LINK, float(np.round(ks[l, i, 0] * (BOTM[l - 1] if l else TOP) / 12.5 * D - ks[l, i, 0] * BOTM[l] / 12.5 * D, 3)), T_BG]
                   for l in range(NLAY) for i in range(NROW)]
            wel = [[BW, -Q_BW, T_BG, "BW"]]
        flopy.mf6.ModflowGwfchd(gwf, auxiliary=["TEMPERATURE"], stress_period_data=chd, pname="regional")
        flopy.mf6.ModflowGwfghb(gwf, auxiliary=["TEMPERATURE"], stress_period_data=lnk, pname="link")
        flopy.mf6.ModflowGwfwel(gwf, auxiliary=["TEMPERATURE"], boundnames=True, stress_period_data=wel, pname="wells")
        flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"gwf_{tag}.hds", budget_filerecord=f"gwf_{tag}.cbc",
                               saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
        gwe = flopy.mf6.ModflowGwe(sim, modelname=f"gwe_{tag}", save_flows=True)
        flopy.mf6.ModflowGwedis(gwe, length_units="meters", nlay=NLAY, nrow=NROW, ncol=ncol, delr=D, delc=D, top=TOP, botm=BOTM, xorigin=x0)
        flopy.mf6.ModflowGweic(gwe, strt=T_BG)
        flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
        flopy.mf6.ModflowGwecnd(gwe, alh=5.0, ath1=0.5, ath2=0.05, atv=0.05, ktw=KTW, kts=KTS)
        flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CPS, density_solid=RHOS)
        flopy.mf6.ModflowGwessm(gwe, sources=[("regional", "AUX", "TEMPERATURE"), ("link", "AUX", "TEMPERATURE"), ("wells", "AUX", "TEMPERATURE")])
        if tag == "e":
            flopy.mf6.ModflowGwectp(gwe, stress_period_data=[[(l, i, 0), T_BG] for l in range(NLAY) for i in range(NROW)], pname="inflow_temp")
        flopy.mf6.ModflowGweoc(gwe, temperature_filerecord=f"gwe_{tag}.ucn", budget_filerecord=f"gwe_{tag}.cbc",
                               saverecord=[("TEMPERATURE", "LAST"), ("BUDGET", "LAST")])
        flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea=f"gwf_{tag}", exgmnameb=f"gwe_{tag}", filename=f"{tag}.gwfgwe")
        imsf = flopy.mf6.ModflowIms(sim, filename=f"gwf_{tag}.ims", **IMS_F)
        imse = flopy.mf6.ModflowIms(sim, filename=f"gwe_{tag}.ims", **IMS_E)
        sim.register_ims_package(imsf, [f"gwf_{tag}"])
        sim.register_ims_package(imse, [f"gwe_{tag}"])
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, buf[-10:]
    for p in ws.iterdir():
        if p.suffix in (".hds", ".cbc", ".ucn", ".grb", ".lst"):
            p.unlink()


def operation():
    """month, present operation (flow m3/h, injection temperature C), planned operation."""
    rows = []
    for m in range(1, 13):
        summer = m in (5, 6, 7, 8, 9)
        rows.append((m, 30, 19.0, 52 if summer else 18, 24.0 if summer else 16.0))
    return rows


def main():
    write_model(OUT / "model")
    with open(OUT / "plant_operation.csv", "w") as f:
        f.write("month,present_flow_m3_per_h,present_injection_temp_C,planned_flow_m3_per_h,planned_injection_temp_C\n")
        for r in operation():
            f.write("%d,%d,%.1f,%d,%.1f\n" % r)
    size = sum(p.stat().st_size for p in OUT.rglob("*") if p.is_file())
    print("inputs written,", round(size / 1e6, 2), "MB")


if __name__ == "__main__":
    main()
