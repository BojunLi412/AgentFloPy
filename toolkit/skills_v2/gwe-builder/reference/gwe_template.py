"""Verified GWF + GWE heat-transport template (MF6 6.6.2, flopy 3.9). Copy and edit; do not import.

One simulation, two models, two IMS, one GWF-GWE exchange.
Units: meters, DAYS, joules, kg, deg C. Every rate is per DAY: W (J/s) * 86400 -> J/d.

Source modes (pick one or combine; see SKILL.md §1 Choose table):
  "chd_aux"     inflowing boundary water carries temperature  -> CHD auxiliary + SSM
  "ctp"         boundary cells are held at a temperature       -> CTP
  "ic_zone"     warm zone already in the aquifer at t=0        -> GWE IC strt
  "well"        warm/cold water injection well                 -> WEL auxiliary + SSM
  "esl"         direct heat input (W), no water added          -> ESL (no flow here)
  "conduction"  no flow, left cell held at T_SRC (erfc test)   -> CTP, equal CHD heads

Run:  python gwe_template.py --mode chd_aux --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

SEC_PER_DAY = 86400.0
# ---------------------------------------------------------------- inputs (m, d, J, kg, C)
NLAY, NROW, NCOL = 1, 1, 300
DELR, DELC = 0.5, 1.0            # m
TOP, BOTM = 10.0, 0.0            # m
K = 50.0                         # m/d
H_LEFT, H_RIGHT = 10.0, 8.0      # m
POROSITY = 0.25
ALPHA_L, ALPHA_TH = 0.5, 0.05    # m
# PITFALL P1: conductivities are energy/(TIME*length*C) in MODEL time units.
# W/m/C = J/s/m/C must be multiplied by 86400 when time_units="DAYS".
KTW = 0.58 * SEC_PER_DAY         # water, J/d/m/C  (0.58 W/m/C)
KTS = 2.5 * SEC_PER_DAY          # solid grains, J/d/m/C (2.5 W/m/C)
RHO_W, C_W = 1000.0, 4184.0      # kg/m3, J/kg/C   (MF6 defaults if omitted)
RHO_S, C_S = 2650.0, 880.0       # kg/m3 (grain, not bulk), J/kg/C (NOT kJ/kg/C)
T_AMB, T_SRC = 10.0, 25.0        # C
Q_WELL = 2.0                     # m3/d injection (positive)
ESL_W = 100.0                    # W of heat input -> J/d below
PERLEN, NSTP = 100.0, 400        # d

SIM, GWF, GWE = "sim", "flow", "heat"


def build(ws: Path, exe: str, mode: str) -> flopy.mf6.MFSimulation:
    no_flow = mode in ("conduction", "esl")
    h_right = H_LEFT if no_flow else H_RIGHT
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(PERLEN, NSTP, 1.0)])

    # ---- GWF --------------------------------------------------------------
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    # PITFALL P13: CREATE the flow IMS object before the GWE IMS (mfsim.nam follows creation
    # order, not register order); one IMS per model.
    ims_f = flopy.mf6.ModflowIms(sim, filename=f"{GWF}.ims", complexity="SIMPLE")
    sim.register_ims_package(ims_f, [GWF])
    # PITFALL P12: always pass nlay, nrow AND ncol; flopy defaults nrow=ncol=2.
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfic(gwf, strt=H_LEFT)
    # PITFALL P17: save_saturation=True (with save_flows) is required to reuse this .cbc via GWE FMI.
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True, save_saturation=True)

    # PITFALL P2: EVERY inflow boundary needs aux TEMPERATURE + an SSM entry,
    # including boundaries at ambient temperature. Unlisted inflow enters at 0 C.
    # PITFALL P15: the aux name here must equal the SSM auxname (else MF6 error).
    t_in = T_SRC if mode == "chd_aux" else T_AMB
    chd = [[(k, i, 0), H_LEFT, t_in] for k in range(NLAY) for i in range(NROW)]
    chd += [[(k, i, NCOL - 1), h_right, T_AMB] for k in range(NLAY) for i in range(NROW)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD-1")
    sources = [("CHD-1", "AUX", "TEMPERATURE")]

    if mode == "well":
        wcell = (0, NROW // 2, NCOL // 10)
        # Injection is Q > 0. A pumping well (Q < 0) removes heat at the cell temperature.
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[wcell, Q_WELL, T_SRC]],
                                auxiliary=["TEMPERATURE"], pname="WEL-1")
        sources.append(("WEL-1", "AUX", "TEMPERATURE"))

    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")],
                           printrecord=[("BUDGET", "ALL")])

    # ---- GWE --------------------------------------------------------------
    gwe = flopy.mf6.ModflowGwe(sim, modelname=GWE, save_flows=True)
    ims_e = flopy.mf6.ModflowIms(sim, filename=f"{GWE}.ims", complexity="SIMPLE",
                                 linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims_e, [GWE])
    # PITFALL P8: GWE DIS must be identical to GWF DIS. A different delr runs to
    # "Normal termination" with 0 % discrepancy and a wrong answer (no check by MF6).
    flopy.mf6.ModflowGwedis(gwe, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC, top=TOP, botm=BOTM)

    # PITFALL P3: flopy's ModflowGweic default strt=0.0 writes CONSTANT 0.0. Always set ambient T.
    strt = np.full((NLAY, NROW, NCOL), T_AMB)
    if mode == "ic_zone":
        strt[:, :, 20:60] = T_SRC
    flopy.mf6.ModflowGweic(gwe, strt=strt)
    # PITFALL P7: never omit ADV when there is flow (energy piles up: 375 C from a 25 C source).
    # PITFALL P9: default scheme is UPSTREAM (numerical dispersion); use TVD.
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    # PITFALL P6: KTS omitted = 0 (solid does not conduct); no error.
    # PITFALL P11: xt3d_off=True is only safe here because flow is 1D and grid-aligned.
    # For 2D/3D radial or oblique flow (wells) with alh != ath, drop xt3d_off.
    flopy.mf6.ModflowGwecnd(gwe, alh=ALPHA_L, ath1=ALPHA_TH, ktw=KTW, kts=KTS, xt3d_off=True)
    # PITFALL P4: density_solid is the GRAIN density; heat capacities in J/kg/C (not kJ).
    # P16: omitting density_solid / heat_capacity_solid is an MF6 error.
    flopy.mf6.ModflowGweest(gwe, porosity=POROSITY, density_water=RHO_W, heat_capacity_water=C_W,
                            density_solid=RHO_S, heat_capacity_solid=C_S)
    # PITFALL P14: SSM is required whenever GWF has boundary packages, even in a CTP-only model.
    flopy.mf6.ModflowGwessm(gwe, sources=sources)

    if mode in ("ctp", "conduction"):
        ctp = [[(k, i, 0), T_SRC] for k in range(NLAY) for i in range(NROW)]
        flopy.mf6.ModflowGwectp(gwe, stress_period_data=ctp, pname="CTP-1")
    if mode == "esl":
        # PITFALL P1: senerrate is energy per MODEL time unit (J/d), not W.
        flopy.mf6.ModflowGweesl(gwe, stress_period_data=[[(0, 0, NCOL // 2), ESL_W * SEC_PER_DAY]],
                                pname="ESL-1")

    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord=f"{GWE}.ucn", budget_filerecord=f"{GWE}.cbc",
                           saverecord=[("TEMPERATURE", "ALL"), ("BUDGET", "LAST")],
                           # PITFALL P10: without BUDGET ALL only the LAST step's balance is printed.
                           printrecord=[("BUDGET", "ALL")])

    # Same-simulation coupling. For flow from a separate earlier run use FMI (P17).
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea=GWF, exgmnameb=GWE)
    return sim


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="chd_aux",
                    choices=["chd_aux", "ctp", "ic_zone", "well", "esl", "conduction"])
    ap.add_argument("--ws", default="gwe_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    sim = build(Path(a.ws), a.exe, a.mode)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        # Never swallow this; the error is at the end of mfsim.lst / buff.
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    t = sim.get_model(GWE).output.temperature().get_data()
    print(f"mode={a.mode}  final T: min={t.min():.4g} max={t.max():.4g} C")


if __name__ == "__main__":
    main()
