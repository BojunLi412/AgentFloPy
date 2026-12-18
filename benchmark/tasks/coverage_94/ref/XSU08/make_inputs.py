"""XSU08 inputs: the Harbour Quarter ATES model (regional model with a nested local model, flow and heat: two GWF
and two GWE models joined by a GWF-GWF and a GWE-GWE exchange), the operating schedule and the 24 parameter sets.
Writes inputs/XSU08/. Fixed seed.

The delivered model is the consultant's "first-summer" run: one stress period in which the warm well injects at
24 C and the cold well only pumps. Settings that matter for the task:
  - the MWE package holds an injection temperature for the warm well only (the cold well has never injected);
  - heat advection uses upstream weighting in both GWE models and in the GWE-GWE exchange (the request asks for TVD);
  - parameters live in both the regional and the local model (NPF, EST, CND of reg/loc and regt/loct);
  - the wells are multi-aquifer wells (MAW) screened in layers 2 and 3; their temperature is in MWE.
"""
from __future__ import annotations

import shutil
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
OUT = Path(__file__).resolve().parents[2] / "inputs" / "XSU08"
# regional (parent) grid
NLAY, PR, PC, PD = 4, 20, 30, 40.0
TOP, BOTM = 0.0, [-10.0, -22.0, -34.0, -44.0]
HOLE_R, HOLE_C = (7, 13), (9, 15)         # parent rows 8-13 and columns 10-15 (0-based half-open) are replaced by the local model
NREF = 4                                  # 10 m local cells
K_UP, K_LOW, K_CLAY = 12.0, 35.0, 1.0e-3  # m/d
POR_AQ, POR_CLAY = 0.30, 0.40
RHO_S, CP_S = 2650.0, 830.0               # kg/m3, J/kg/K
RHO_W, CP_W = 1000.0, 4180.0
KT_W, KT_S_AQ, KT_S_CLAY = 0.58, 3.2, 1.8  # W/m/K
ALPHA_L = 1.0
T_AMB, T_WARM, T_COLD = 11.0, 24.0, 6.0
GRADIENT = 0.0015
Q_M3H = 20.0
WARM = (16, 9)                            # local row, col (0-based): x = 455 m, y = 355 m
COLD = (7, 9)                             # 90 m north of the warm well: x = 455 m, y = 445 m
N_SETS = 24


def lhs(rng, n):
    return (rng.permutation(n) + rng.random(n)) / n


def exchange_data():
    """Horizontal connections between the regional cells around the hole and the local edge cells, all layers."""
    r0, r1 = HOLE_R
    c0, c1 = HOLE_C
    nl = NREF * (r1 - r0)
    ex = []
    cd = PD / 2 + PD / NREF / 2
    for k in range(NLAY):
        for i in range(nl):                 # west and east faces
            pr = r0 + i // NREF
            ex.append(((k, pr, c0 - 1), (k, i, 0), 1, PD / 2, PD / NREF / 2, PD / NREF, 0.0, cd))
            ex.append(((k, pr, c1), (k, i, nl - 1), 1, PD / 2, PD / NREF / 2, PD / NREF, 180.0, cd))
        for j in range(nl):                 # north and south faces
            pc = c0 + j // NREF
            ex.append(((k, r0 - 1, pc), (k, 0, j), 1, PD / 2, PD / NREF / 2, PD / NREF, 270.0, cd))
            ex.append(((k, r1, pc), (k, nl - 1, j), 1, PD / 2, PD / NREF / 2, PD / NREF, 90.0, cd))
    return ex


def make_sim(ws):
    r0, r1 = HOLE_R
    c0, c1 = HOLE_C
    nl = NREF * (r1 - r0)
    dl = PD / NREF
    sim = flopy.mf6.MFSimulation(sim_name="ates", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(150.0, 10, 1.0)])
    ims_f = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=[1e-5, "STRICT"],
                                 outer_maximum=100, inner_maximum=300, linear_acceleration="BICGSTAB", filename="flow.ims")
    ims_e = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-7, inner_dvclose=1e-8, rcloserecord=[1e-2, "STRICT"],
                                 outer_maximum=100, inner_maximum=300, linear_acceleration="BICGSTAB", filename="heat.ims")
    idom_p = np.ones((NLAY, PR, PC), dtype=int)
    idom_p[:, r0:r1, c0:c1] = 0
    kh = [K_CLAY, K_UP, K_LOW, K_CLAY]
    por = [POR_CLAY, POR_AQ, POR_AQ, POR_CLAY]
    kts = [KT_S_CLAY, KT_S_AQ, KT_S_AQ, KT_S_CLAY]
    grids = {"reg": dict(nrow=PR, ncol=PC, d=PD, idomain=idom_p, xorigin=0.0, yorigin=0.0),
             "loc": dict(nrow=nl, ncol=nl, d=dl, idomain=1, xorigin=c0 * PD, yorigin=(PR - r1) * PD)}
    for name, g in grids.items():
        gwf = flopy.mf6.ModflowGwf(sim, modelname=name, save_flows=True)
        flopy.mf6.ModflowGwfdis(gwf, length_units="METERS", nlay=NLAY, nrow=g["nrow"], ncol=g["ncol"], delr=g["d"], delc=g["d"],
                                top=TOP, botm=BOTM, idomain=g["idomain"], xorigin=g["xorigin"], yorigin=g["yorigin"])
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=kh, k33=[v / 10.0 for v in kh], save_specific_discharge=True)
        flopy.mf6.ModflowGwfic(gwf, strt=20.0)
        if name == "reg":
            hw = 20.0
            he = hw - GRADIENT * (PC - 1) * PD
            chd = [((k, i, 0), hw, T_AMB) for k in (1, 2) for i in range(PR)] + [((k, i, PC - 1), he, T_AMB) for k in (1, 2) for i in range(PR)]
            flopy.mf6.ModflowGwfchd(gwf, auxiliary=["TEMPERATURE"], stress_period_data=chd, pname="CHD")
        else:
            q = Q_M3H * 24.0
            pk = [(0, 0.2, BOTM[2], 20.0, "THIEM", 2), (1, 0.2, BOTM[2], 20.0, "THIEM", 2)]
            cn = []
            for w, (r, c) in enumerate((WARM, COLD)):
                cn.append((w, 0, (1, r, c), BOTM[0], BOTM[1], 0.0, 0.0))
                cn.append((w, 1, (2, r, c), BOTM[1], BOTM[2], 0.0, 0.0))
            flopy.mf6.ModflowGwfmaw(gwf, boundnames=True, nmawwells=2,
                                    packagedata=[(0, 0.2, BOTM[2], 20.0, "THIEM", 2, "WARM"), (1, 0.2, BOTM[2], 20.0, "THIEM", 2, "COLD")],
                                    connectiondata=cn, perioddata={0: [(0, "RATE", q), (1, "RATE", -q)]}, pname="WELLS",
                                    save_flows=True)
        flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{name}.hds", budget_filerecord=f"{name}.cbc",
                               saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
        sim.register_ims_package(ims_f, [name])
    flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="reg", exgmnameb="loc", nexg=len(exchange_data()),
                            auxiliary=["ANGLDEGX", "CDIST"], exchangedata=exchange_data(), filename="reg_loc.gwfgwf")
    for name, g in grids.items():
        gwe = flopy.mf6.ModflowGwe(sim, modelname=name + "t", save_flows=True)
        flopy.mf6.ModflowGwedis(gwe, length_units="METERS", nlay=NLAY, nrow=g["nrow"], ncol=g["ncol"], delr=g["d"], delc=g["d"],
                                top=TOP, botm=BOTM, idomain=g["idomain"], xorigin=g["xorigin"], yorigin=g["yorigin"])
        flopy.mf6.ModflowGweic(gwe, strt=T_AMB)
        flopy.mf6.ModflowGweadv(gwe, scheme="UPSTREAM")
        flopy.mf6.ModflowGwecnd(gwe, alh=ALPHA_L, ath1=ALPHA_L / 10.0, ktw=KT_W * 86400.0, kts=[v * 86400.0 for v in kts])
        flopy.mf6.ModflowGweest(gwe, porosity=por, heat_capacity_water=CP_W, density_water=RHO_W, heat_capacity_solid=CP_S,
                                density_solid=RHO_S)
        if name == "reg":
            flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", "TEMPERATURE")])
        else:
            flopy.mf6.ModflowGwessm(gwe)
            flopy.mf6.ModflowGwemwe(gwe, flow_package_name="WELLS", boundnames=True,
                                    packagedata=[(0, T_AMB, 0.0, 0.1, "WARM"), (1, T_AMB, 0.0, 0.1, "COLD")],
                                    mweperioddata={0: [(0, "RATE", T_WARM)]}, pname="WELLST", filename="loct.mwe")
        flopy.mf6.ModflowGweoc(gwe, temperature_filerecord=f"{name}t.ucn", budget_filerecord=f"{name}t.cbc",
                               saverecord=[("TEMPERATURE", "LAST"), ("BUDGET", "LAST")])
        flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea=name, exgmnameb=name + "t", filename=f"{name}.gwfgwe")
        sim.register_ims_package(ims_e, [name + "t"])
    flopy.mf6.ModflowGwegwe(sim, exgtype="GWE6-GWE6", exgmnamea="regt", exgmnameb="loct", gwfmodelname1="reg", gwfmodelname2="loc",
                            nexg=len(exchange_data()), auxiliary=["ANGLDEGX", "CDIST"],
                            exchangedata=exchange_data(), filename="regt_loct.gwegwe")
    return sim


if __name__ == "__main__":
    md = OUT / "model"
    if md.exists():
        shutil.rmtree(md)
    md.mkdir(parents=True)
    sim = make_sim(md)
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, "\n".join(buf[-30:])
    t = flopy.utils.HeadFile(md / "loct.ucn", text="TEMPERATURE").get_data()
    print("local temperature range after the first summer", t.min(), t.max(), "at warm well cells", t[1, WARM[0], WARM[1]], t[2, WARM[0], WARM[1]])
    tp = flopy.utils.HeadFile(md / "regt.ucn", text="TEMPERATURE").get_data()
    print("regional temperature range", tp[np.abs(tp) < 1e20].min(), tp[np.abs(tp) < 1e20].max())
    for p in list(md.iterdir()):
        if p.suffix in (".hds", ".cbc", ".bud", ".lst", ".grb", ".ucn") or p.name.startswith("."):
            p.unlink()
    print(sorted(p.name for p in md.iterdir()), sum(p.stat().st_size for p in md.iterdir()) / 1e6, "MB")
    (OUT / "operation_schedule.csv").write_text(
        "phase,days,warm_well_m3_per_h,cold_well_m3_per_h\n"
        "charge,150,20,-20\n"
        "rest_autumn,32,0,0\n"
        "discharge,150,-20,20\n"
        "rest_spring,33,0,0\n")
    rng = np.random.default_rng(80808)
    u = np.column_stack([lhs(rng, N_SETS) for _ in range(6)])
    ku = 10 ** (np.log10(6.0) + u[:, 0] * np.log10(24.0 / 6.0))
    kl = 10 ** (np.log10(18.0) + u[:, 1] * np.log10(70.0 / 18.0))
    kts = 2.2 + 2.0 * u[:, 2]
    al = 10 ** (np.log10(0.4) + u[:, 3] * np.log10(4.0 / 0.4))
    por = 0.24 + 0.12 * u[:, 4]
    grad = 0.0004 + 0.0036 * u[:, 5]
    with open(OUT / "parameter_sets.csv", "w") as f:
        f.write("set,k_upper_m_per_d,k_lower_m_per_d,kt_solid_W_per_m_K,alpha_L_m,porosity,gradient\n")
        for i in range(N_SETS):
            f.write(f"{i + 1},{ku[i]:.2f},{kl[i]:.2f},{kts[i]:.2f},{al[i]:.2f},{por[i]:.3f},{grad[i]:.5f}\n")
    print(open(OUT / "parameter_sets.csv").read()[:300])
