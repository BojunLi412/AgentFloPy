"""Verified UZF template (MF6 6.8.1, flopy 3.11.0). Copy and edit; do not import.

Units: meters and DAYS throughout (vks in m/d, finf/pet in m/d, extdp/surfdep in m).
finf in mm/yr -> / 365000 m/d; mm/d -> / 1000. TDIS time_units is only a LABEL.
Pass EVERY UZF column explicitly (packagedata has 10 fields, perioddata 8 fields).

Modes (see SKILL.md decision table):
  "column"     1D column, 10 stacked 5 m layers, water table 7.5 m held by a GHB.
               Step infiltration into a dry (thtr) profile -> delayed recharge.
               Check: wetting-front arrival at the water table vs the kinematic wave.
  "et"         1-layer column, water table 3 m below land surface, PET > FINF.
               UZ ET (unsat_etwc) + groundwater ET (square_gwet) -> UZET + GWET = PET.
  "hillslope"  2D cross-section, 1 km, land surface 20 -> 10 m, aquifer thinning downslope,
               CHD stream at the toe. Water table reaches land surface downslope:
               rejected infiltration (REJ-INF) + groundwater seepage (DRN at land surface).
  "uzt"        "column" + GWT with UZT: solute in the infiltration (C = 1) travels with
               the wetting front to the water table.

Run:  python uzf_template.py --mode column --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

# ---------------------------------------------------------------- soil (Brooks-Corey), m and d
VKS = 1.0                # m/d  saturated VERTICAL K of the unsaturated zone (UZF uses this, not NPF k)
THTR, THTS = 0.05, 0.35  # residual / saturated water content
EPS = 3.5                # Brooks-Corey exponent; MF6 accepts 3.5 <= eps <= 14 only
SY = THTS - THTR         # PITFALL: STO sy must equal thts - thtr (else wrong water-table rise)
SURFDEP = 0.5            # m; PITFALL: rejection starts once the water table is within surfdep of top
K_SAT = 1.0              # m/d  NPF k of the aquifer (independent of VKS)

# ---------------------------------------------------------------- column / uzt
TOP_C, NLAY_C, WT_C = 50.0, 10, 7.5   # land surface, stacked layers (5 m each), water table
FINF_C = 0.002           # m/d (730 mm/yr)
PERLEN_C, NSTP_C = 1500.0, 300        # 5 d steps; arrival ~1080 d
C_INF = 1.0              # uzt: concentration of the infiltrating water

# ---------------------------------------------------------------- et
TOP_E, WT_E = 50.0, 47.0  # water table 3 m deep, inside the extinction depth
FINF_E, PET_E, EXTDP_E = 0.004, 0.005, 5.0   # m/d, m/d, m
EXTWC_E = 0.08            # PITFALL: ET stops when theta <= extwc; must be below the wet theta
PERLEN_E, NSTP_E = 365.0, 73

# ---------------------------------------------------------------- hillslope
NCOL_H, DELR_H = 40, 25.0
K_H, VKS_H, FINF_H, SURFDEP_H = 5.0, 0.5, 5.0e-4, 0.2
H_STREAM = 9.5            # CHD in the last column (stream at the toe)
NYR_H = 20

SIM, GWF, GWT = "sim", "gwf", "gwt"


def theta_eq(finf: float, vks: float = VKS, thtr: float = THTR, thts: float = THTS, eps: float = EPS) -> float:
    """Water content that carries a steady flux finf by gravity drainage (Brooks-Corey)."""
    return thtr + (thts - thtr) * (min(finf, vks) / vks) ** (1.0 / eps)


def kinematic_arrival(finf: float, depth: float, thti: float = THTR, vks: float = VKS,
                      thtr: float = THTR, thts: float = THTS, eps: float = EPS) -> float:
    """Days for a sharp wetting front (step finf into uniform thti) to travel depth m."""
    ki = vks * ((thti - thtr) / (thts - thtr)) ** eps
    return depth * (theta_eq(finf, vks, thtr, thts, eps) - thti) / (finf - ki)


def _solver(sim, name, models, newton=True):
    ims = flopy.mf6.ModflowIms(sim, filename=f"{name}.ims", complexity="MODERATE" if newton else "SIMPLE",
                               linear_acceleration="BICGSTAB", outer_dvclose=1e-6, inner_dvclose=1e-8,
                               outer_maximum=300)
    sim.register_ims_package(ims, models)


def build(ws: Path, exe: str, mode: str, newton: bool = True, extra_rch: float = 0.0) -> flopy.mf6.MFSimulation:
    """newton / extra_rch exist only for the selftest negative controls. Keep newton=True."""
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    if mode == "hillslope":
        per = [(365.0 * NYR_H, 40, 1.1)]
    elif mode == "et":
        per = [(PERLEN_E, NSTP_E, 1.0)]
    else:
        per = [(PERLEN_C, NSTP_C, 1.0)]
    # PITFALL: time_units is a label. vks, finf, pet and perlen must share one unit (days).
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(per), perioddata=per)

    # PITFALL: UZF cells in dry GWF cells (stacked layers above the water table) receive NO
    # infiltration without Newton: INFILTRATION = 0, Normal termination. Use NEWTON.
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True,
                               newtonoptions="NEWTON" if newton else None)
    _solver(sim, GWF, [GWF], newton)

    uzf_opts: dict = {}
    if mode in ("column", "uzt"):
        nlay, nrow, ncol = NLAY_C, 1, 1
        top = TOP_C
        botm = list(np.linspace(TOP_C, 0.0, NLAY_C + 1)[1:])
        delr = delc = 1.0
        strt = WT_C
        k = K_SAT
    elif mode == "et":
        nlay, nrow, ncol = 1, 1, 1
        top, botm, delr, delc, strt, k = TOP_E, [0.0], 1.0, 1.0, WT_E, K_SAT
    else:  # hillslope
        nlay, nrow, ncol = 1, 1, NCOL_H
        x = (np.arange(NCOL_H) + 0.5) * DELR_H
        top = 20.0 - 10.0 * x / (NCOL_H * DELR_H)
        botm = [8.0 * x / (NCOL_H * DELR_H)]          # aquifer thins downslope -> seepage
        delr, delc = DELR_H, 1.0
        strt = np.maximum(9.0, botm[0] + 0.5)
        k = K_H
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=top, botm=botm)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    # UZF cells must be convertible for the water table to move through them.
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=k, save_specific_discharge=True)
    # PITFALL: sy = thts - thtr. A mismatch shifts the water table by metres (SKILL.md P4).
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=SY, transient={0: True})

    if mode in ("column", "uzt", "et"):
        wt = WT_E if mode == "et" else WT_C
        # A GHB with a large conductance holds the water table (a nearby river, a regional level).
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[(nlay - 1, 0, 0), wt, 1.0e4]], pname="GHB-1")
    else:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, NCOL_H - 1), H_STREAM]], pname="CHD-1")

    # ---------------------------------------------------------------- UZF
    # packagedata: ifno, cellid, landflag, ivertcon, surfdep, vks, thtr, thts, thti, eps
    # PITFALL: flopy converts ifno AND ivertcon from 0-based: pass ivertcon = ifno of the cell
    # below (0-based) or -1 for "none". ivertcon = 0 is written as 1 = the FIRST cell (a
    # self-reference in a 1-cell model: all infiltration vanishes, UZF budget 200 %).
    pd, spd = [], []
    if mode in ("column", "uzt"):
        # PITFALL: landflag = 1 only in the top cell of each column. landflag = 1 plus finf on the
        # buried cells applies finf again in every layer (INFILTRATION x3, UZF budget 100 %).
        # PITFALL: ivertcon must chain each cell to the one below; 0 (none) dumps the water into
        # the GWF cell at the bottom of layer 1 (front arrived after 122 d instead of 322 d).
        for kk in range(NLAY_C):
            pd.append([kk, (kk, 0, 0), 1 if kk == 0 else 0, kk + 1 if kk < NLAY_C - 1 else -1,
                       SURFDEP, VKS, THTR, THTS, THTR, EPS])
        # perioddata: ifno, finf, pet, extdp, extwc, ha, hroot, rootact, for EVERY UZF cell: FINF and PET on the
        # landflag cell only; EXTDP and EXTWC on every cell of the column. PITFALL (v2.7, step 2b MPK09): with ET
        # on, a stacked cell without its own EXTDP (0) draws no ET, so ET comes from the land cell only (top
        # 0.5 m instead of a 1.5 m root zone: +21 % load). This mode has no ET (extdp 0 everywhere).
        spd = [[kk, FINF_C if kk == 0 else 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] for kk in range(NLAY_C)]
    elif mode == "et":
        # PITFALL: start at the equilibrium water content, not thtr, when the question is about
        # the long-term state: a steady-state stress period does NOT initialise the UZ profile.
        thti = theta_eq(FINF_E)
        pd.append([0, (0, 0, 0), 1, -1, SURFDEP, VKS, THTR, THTS, thti, EPS])
        # ha, hroot, rootact are read but used only with unsat_etae (fragile: SKILL.md P20).
        spd = [[0, FINF_E, PET_E, EXTDP_E, EXTWC_E, 0.0, 0.0, 0.0]]
        # PITFALL: simulate_et alone gives UZ ET only; add square_gwet (or linear_gwet) for the
        # water-table part, else ET is silently short (here -57 %). PET is ignored without simulate_et.
        uzf_opts = dict(simulate_et=True, unsat_etwc=True, square_gwet=True)
    else:
        for j in range(NCOL_H - 1):                    # no UZF in the CHD cell
            pd.append([j, (0, 0, j), 1, -1, SURFDEP_H, VKS_H, THTR, THTS, THTR, EPS])
            spd.append([j, FINF_H, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        # PITFALL: without an outlet, the head rises above land surface with no error. Seepage:
        # DRN at land surface (MF6-recommended over simulate_gwseep), scaled over DDRN = surfdep.
        cells = range(NCOL_H - 1)
        flopy.mf6.ModflowGwfdrn(gwf, auxiliary=["DDRN"], auxdepthname="DDRN", pname="DRN-1",
                                stress_period_data=[[(0, 0, j), float(top[j]), K_H * DELR_H * 1.0 / 1.0, SURFDEP_H]
                                                    for j in cells])
    # PITFALL: ntrailwaves = 2 changed the recharge to the water table by +46 % with no error;
    # keep >= 7 (the default). Too few nwavesets stops MF6 with "NWAVESETS needs to be increased".
    flopy.mf6.ModflowGwfuzf(gwf, pname="UZF-1", nuzfcells=len(pd), ntrailwaves=7, nwavesets=40,
                            packagedata=pd, perioddata={0: spd}, save_flows=True,
                            budget_filerecord=f"{GWF}.uzf.cbc", wc_filerecord=f"{GWF}.uzf.wc", **uzf_opts)
    if extra_rch:
        # PITFALL (negative control only): RCH on top of UZF adds recharge twice.
        flopy.mf6.ModflowGwfrcha(gwf, recharge=extra_rch, pname="RCH-1")

    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
                           # PITFALL: without printrecord BUDGET ALL the .lst holds one GWF and one
                           # UZF budget per period only; the check reads every step.
                           printrecord=[("BUDGET", "ALL")])

    if mode == "uzt":
        gwt = flopy.mf6.ModflowGwt(sim, modelname=GWT, save_flows=True)
        _solver(sim, GWT, [GWT], newton=False)
        # PITFALL: MF6 does not check that GWT DIS matches GWF DIS. Reuse the same variables.
        flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=top, botm=botm)
        flopy.mf6.ModflowGwtic(gwt, strt=0.0)
        # PITFALL: GWT porosity must equal STO sy where the water table moves (recipes-builder P6): with
        # porosity thts (0.35) and sy 0.30 the concentrations hold more mass than the GWT budget took in.
        flopy.mf6.ModflowGwtmst(gwt, porosity=SY)
        flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM")
        flopy.mf6.ModflowGwtssm(gwt)   # GHB inflow enters at C = 0; UZF is handled by UZT, not SSM
        # PITFALL: each UZF cell is ONE well-mixed UZT reservoir. A 100 d pulse through a single
        # 40 m cell peaked at C = 0.31, through 10 stacked cells at 0.63 (plug flow: 1.0).
        # Stack UZF cells (as here) to resolve solute travel in the vadose zone.
        flopy.mf6.ModflowGwtuzt(gwt, flow_package_name="UZF-1", pname="UZT-1",
                                packagedata=[[kk, 0.0] for kk in range(NLAY_C)],
                                uztperioddata={0: [[0, "INFILTRATION", C_INF]]}, save_flows=True,
                                concentration_filerecord=f"{GWT}.uzt.ucn", budget_filerecord=f"{GWT}.uzt.cbc")
        flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{GWT}.ucn", budget_filerecord=f"{GWT}.cbc",
                               saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
                               printrecord=[("BUDGET", "ALL")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)
    return sim


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="column", choices=["column", "et", "hillslope", "uzt"])
    ap.add_argument("--ws", default="uzf_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    sim = build(Path(a.ws), a.exe, a.mode)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        # PITFALL: some UZF input (finf < 0, unsat_etae with theta <= extwc) crashes MF6 with a
        # Fortran "forrtl: error" in stdout and NO ERROR REPORT in mfsim.lst. Print the buffer.
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    cbc = sim.get_model(GWF).output.budget()
    g = cbc.get_data(text="UZF-GWRCH")[-1]
    print(f"mode={a.mode}  final UZF-GWRCH = {float(np.sum(g['q'])):.5g} m3/d")
    if a.mode in ("column", "uzt"):
        print(f"  kinematic-wave arrival at the water table: {kinematic_arrival(FINF_C, TOP_C - WT_C):.1f} d")


if __name__ == "__main__":
    main()
