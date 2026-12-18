"""Verified GWF + GWT template (MF6 6.6.2, flopy 3.9). Copy and edit; do not import.

One simulation, two models, two IMS, one GWF-GWT exchange.
Units: meters and DAYS throughout. Convert every input to m and d before use.

Source modes (pick one or combine; see SKILL.md §1 Choose table):
  "chd_aux"  inflowing boundary water carries concentration   -> CHD auxiliary + SSM
  "cnc"      boundary cells are held at a concentration       -> CNC
  "plume"    mass already in the aquifer at t=0               -> GWT IC strt
  "well"     injection well carries concentration             -> WEL auxiliary + SSM

Run:  python gwt_template.py --mode chd_aux --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

# ---------------------------------------------------------------- inputs (m, d)
NLAY, NROW, NCOL = 1, 1, 200
DELR, DELC = 1.0, 1.0            # m
TOP, BOTM = 10.0, 0.0            # m
K = 10.0                         # m/d  (1e-4 m/s -> * 86400)
H_LEFT, H_RIGHT = 10.0, 9.0      # m, heads kept above BOTM
POROSITY = 0.25
ALPHA_L, ALPHA_TH = 0.5, 0.05    # m
DIFFC = 0.0                      # m2/d (1e-9 m2/s -> * 86400)
C_SOURCE = 1.0                   # any consistent concentration unit
PERLEN, NSTP = 60.0, 240         # d

SIM, GWF, GWT = "sim", "flow", "trans"


def build(ws: Path, exe: str, mode: str) -> flopy.mf6.MFSimulation:
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(PERLEN, NSTP, 1.0)])

    # ---- GWF --------------------------------------------------------------
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    # PITFALL (P10): mfsim.nam order follows IMS creation order; create the flow IMS first.
    ims_f = flopy.mf6.ModflowIms(sim, filename=f"{GWF}.ims", complexity="SIMPLE")
    sim.register_ims_package(ims_f, [GWF])
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfic(gwf, strt=H_LEFT)
    # PITFALL: save_specific_discharge is needed for velocity checks and PRT/plots.
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True, save_saturation=True)

    # PITFALL: the aux variable name must match the SSM entry exactly, and pname
    # is what SSM refers to. A missing SSM entry means inflow enters at C = 0.
    chd_aux = C_SOURCE if mode == "chd_aux" else 0.0
    chd = [[(k, i, 0), H_LEFT, chd_aux] for k in range(NLAY) for i in range(NROW)]
    chd += [[(k, i, NCOL - 1), H_RIGHT, 0.0] for k in range(NLAY) for i in range(NROW)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")

    if mode == "well":
        wcell = (0, NROW // 2, NCOL // 5)
        # Injection is positive Q in MF6. Keep the rate small relative to throughflow.
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[wcell, 0.5, C_SOURCE]],
                                auxiliary=["CONCENTRATION"], pname="WEL-1")

    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")],
                           # PITFALL (P9): without printrecord only the last step of each period is printed.
                           printrecord=[("BUDGET", "ALL")])

    # ---- GWT --------------------------------------------------------------
    gwt = flopy.mf6.ModflowGwt(sim, modelname=GWT, save_flows=True)
    ims_t = flopy.mf6.ModflowIms(sim, filename=f"{GWT}.ims", complexity="SIMPLE",
                                 linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims_t, [GWT])
    # PITFALL (P7): MF6 does not check that GWT DIS matches GWF DIS. Reuse the same variables.
    flopy.mf6.ModflowGwtdis(gwt, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC, top=TOP, botm=BOTM)

    strt = np.zeros((NLAY, NROW, NCOL))
    if mode == "plume":
        strt[:, :, 20:30] = C_SOURCE
    flopy.mf6.ModflowGwtic(gwt, strt=strt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POROSITY)
    # PITFALL: default UPSTREAM adds large numerical dispersion; use TVD.
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    # XT3D stays on (the MF6 default; v2.7): xt3d_off drops the cross-dispersion terms of flow oblique to
    # the grid, and copies of this line into 2-D / 3-D models were wrong (step 2b HTR01 +13 %, HTR02 +18 %,
    # MTR05 -6 %). Turn it off only for 1-D flow along a grid axis (gwe P11).
    flopy.mf6.ModflowGwtdsp(gwt, alh=ALPHA_L, ath1=ALPHA_TH, diffc=DIFFC)

    sources = [("CHD-1", "AUX", "CONCENTRATION")]
    if mode == "well":
        sources.append(("WEL-1", "AUX", "CONCENTRATION"))
    flopy.mf6.ModflowGwtssm(gwt, sources=sources)

    if mode == "cnc":
        cnc = [[(k, i, 0), C_SOURCE] for k in range(NLAY) for i in range(NROW)]
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=cnc, pname="CNC-1")

    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{GWT}.ucn", budget_filerecord=f"{GWT}.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "LAST")],
                           printrecord=[("BUDGET", "ALL")])

    # Same-simulation coupling. For flow from a separate run, use FMI instead.
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)
    return sim


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="chd_aux", choices=["chd_aux", "cnc", "plume", "well"])
    ap.add_argument("--ws", default="gwt_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    sim = build(Path(a.ws), a.exe, a.mode)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        # PITFALL: never swallow this; the error is at the end of mfsim.lst / buff.
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    c = sim.get_model(GWT).output.concentration().get_data()
    print(f"mode={a.mode}  final C: min={c.min():.4g} max={c.max():.4g}")


if __name__ == "__main__":
    main()
