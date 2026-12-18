"""Verified LAK (+ LKT) template (MF6 6.8.1, flopy 3.11.0). Copy and edit; do not import.

Units: meters and DAYS throughout. LAK rainfall / evaporation are RATES (m/d, multiplied by
the lake surface area); runoff / inflow / withdrawal are VOLUMES per time (m3/d). bedleak is a
LEAKANCE K_bed / b_bed (1/d), not a K. Lake strt is an ELEVATION, not a depth (details.md P3, P5, P7).

Grid: 3 layers (10-5, 5-0, 0 to -20 m), 15 x 15 cells of 100 m, lake over the central 3 x 3 cells.
Modes (see SKILL.md decision table):
  "vertical"    steady flow-through lake sitting ON TOP of layer 1 (lake bottom = model top = 10 m),
                VERTICAL connections to the 9 layer-1 cells below it; CHD west 12.0 / east 10.5 m,
                rain > evap. Gains on the upstream side, loses on the downstream side.
  "horizontal"  steady lake CUT INTO layer 1 (idomain 0 under the lake, bottom 5 m): VERTICAL
                connections to layer 2 below + HORIZONTAL connections to the 12 layer-1 neighbours;
                CHD west 9.0 / east 7.5 m.
  "transient"   "vertical" geometry + STO, 2 periods of 60 d: wet (rain, runoff) then dry
                (evaporation, withdrawal). Lake water balance: dV/dt = P - E + runoff + inflow
                - withdrawal + aquifer exchange.
  "lkt"         "transient" + GWT with LKT: lake starts at C = 100, rain C = 0, runoff C = 10,
                evaporation removes water only (evaporation C = 0), aquifer starts at C = 0.

Run:  python lak_template.py --mode vertical --ws /path/to/ws --exe /path/to/mf6
Check: python ../scripts/check_lak.py WS [--gwt trans]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

# ---------------------------------------------------------------- inputs (m, d)
NLAY, NROW, NCOL = 3, 15, 15
DELR = DELC = 100.0              # m
TOP = 10.0                       # m, land surface
BOTM = [5.0, 0.0, -20.0]         # m
K, K33 = 10.0, 10.0              # m/d (isotropic)
SS, SY = 1.0e-5, 0.2             # 1/m, -
LAKE_CELLS = [(i, j) for i in range(6, 9) for j in range(6, 9)]   # (row, col), 3 x 3 = 90000 m2
BEDLEAK = 0.1                    # 1/d = K_bed / b_bed (e.g. 0.1 m/d over 1 m of sediment)
RAIN, EVAP = 0.002, 0.001        # m/d (mm/d / 1000); multiplied by the lake SURFACE AREA
RUNOFF, WITHDRAWAL = 200.0, 100.0   # m3/d (volumes per time, NOT multiplied by area)
PERLEN, NSTP = 60.0, 30          # transient: two periods of 60 d
C_LAKE0, C_RUNOFF = 100.0, 10.0  # g/m3 (mg/L); lkt mode
POROSITY = 0.25

SIM, GWF, GWT = "sim", "gwf", "trans"
LAK_PNAME, LKT_PNAME = "LAK-1", "LKT-1"
BNAME = "lake1"


def lake_geometry(mode: str):
    """idomain, lake connections, lake bottom and CHD heads (west, east) for a mode."""
    idomain = np.ones((NLAY, NROW, NCOL), dtype=int)
    conn = []   # [ifno, iconn, cellid, claktype, bedleak, belev, telev, connlen, connwidth]
    if mode == "horizontal":
        # PITFALL: a lake that occupies model cells must have those cells REMOVED (idomain 0).
        # Kept active (idomain 1), the lake and the aquifer share the same space: no error, but
        # the exchange changes (tested: aquifer exchange at 100 d 126.2 -> 86.9 m3/d).
        for i, j in LAKE_CELLS:
            idomain[0, i, j] = 0
        for i, j in LAKE_CELLS:
            # VERTICAL: lake bottom = TOP of the connected cell (here 5 m, top of layer 2).
            # belev/telev/connlen/connwidth are ignored for VERTICAL: pass 0.
            conn.append([0, len(conn), (1, i, j), "VERTICAL", BEDLEAK, 0.0, 0.0, 0.0, 0.0])
        lk = set(LAKE_CELLS)
        for i, j in LAKE_CELLS:
            for di, dj in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                n = (i + di, j + dj)
                if n in lk:
                    continue
                # PITFALL: HORIZONTAL needs connlen > 0 (distance lake edge -> cell centre, here
                # DELR/2) and connwidth (the shared face, here DELC). With bedleak NONE the
                # exchange scales with connwidth/connlen (tested connlen 1 vs 50 m: Qh 327 vs 78 m3/d).
                # belev = telev (here both 0) -> MF6 uses the full cell (botm .. top); a narrower
                # belev..telev window cuts the exchange (tested belev 8: Qh 40.3 -> 4.6 m3/d).
                conn.append([0, len(conn), (0, *n), "HORIZONTAL", BEDLEAK, 0.0, 0.0, 0.5 * DELR, DELC])
        return idomain, conn, BOTM[0], (9.0, 7.5)
    for i, j in LAKE_CELLS:
        # Lake on top of the model: connect VERTICALLY to layer 1; lake bottom = TOP.
        # PITFALL: do not type side neighbours as VERTICAL: a vertical connection only exists
        # when the stage is above that cell's TOP (tested: lateral exchange 40.3 -> 0 m3/d).
        conn.append([0, len(conn), (0, i, j), "VERTICAL", BEDLEAK, 0.0, 0.0, 0.0, 0.0])
    return idomain, conn, TOP, (12.0, 10.5)


def build(ws: Path, exe: str, mode: str) -> flopy.mf6.MFSimulation:
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    transient = mode in ("transient", "lkt")
    per = [(PERLEN, NSTP, 1.0)] * 2 if transient else [(1.0, 1, 1.0)]
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(per), perioddata=per)

    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    # PITFALL: LAK's default (substitution) lake solver needs many outer iterations for a steady
    # lake (tested 97-103 outer iterations at bedleak 0.1, 734 at bedleak 1; MODERATE allows 50,
    # COMPLEX 100 -> "Simulation convergence failure").
    # Raise outer_maximum. The 6.8.1 IMPLICIT option converges in 4-6 iterations but gave WRONG
    # answers with Normal termination (perched/drying lake, MILU preconditioner): see details.md P10.
    ims = flopy.mf6.ModflowIms(sim, filename=f"{GWF}.ims", complexity="MODERATE", outer_maximum=500,
                               outer_dvclose=1e-6, inner_dvclose=1e-8, linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims, [GWF])
    idomain, conn, lake_bot, (h_w, h_e) = lake_geometry(mode)
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC, top=TOP,
                            botm=BOTM, idomain=idomain)
    # PITFALL: start aquifer heads below the land surface for a lake that may perch; heads in
    # idomain-0 lake cells are written as 1e30 (HNOFLO): the lake level is NOT in the .hds file.
    flopy.mf6.ModflowGwfic(gwf, strt=0.5 * (h_w + h_e))
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=K, k33=K33, save_specific_discharge=True)
    if transient:
        flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], ss=SS, sy=SY, transient={0: True})
    # CHD aux CONCENTRATION (0 here) is only used by the lkt mode's SSM.
    chd = [[(k, i, j), h_w if j == 0 else h_e, 0.0] for k in range(NLAY) for i in range(NROW)
           for j in (0, NCOL - 1) if idomain[k, i, j] > 0]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")

    # PITFALL: strt is the lake STAGE (an elevation). A depth (e.g. 2 m) below the lake bottom
    # starts the lake EMPTY with no error (tested transient mode, strt 1 vs 11: stage 10.033 vs
    # 11.015 m at 2 d).
    # Steady state: strt does not change the answer (tested 8, 11, 15 -> 11.8883 m).
    strt_lake = lake_bot + 1.0
    if transient:
        pdata = {0: [[0, "rainfall", 2 * RAIN], [0, "evaporation", EVAP], [0, "runoff", RUNOFF]],
                 1: [[0, "rainfall", 0.0], [0, "evaporation", 5 * EVAP], [0, "runoff", 0.0],
                     [0, "withdrawal", WITHDRAWAL]]}
    else:
        pdata = {0: [[0, "rainfall", RAIN], [0, "evaporation", EVAP]]}
    obs = [("stage", "stage", BNAME), ("volume", "volume", BNAME), ("area", "surface-area", BNAME),
           # "lak" (and "conductance") with an integer id NEED id2 = iconn (loud error otherwise);
           # with a boundname they are summed over all connections of the lake.
           # PITFALL: obs "lak" sign is the AQUIFER view (+ = lake loses to the aquifer), the
           # opposite of the GWF term in the lake budget file (+ = aquifer -> lake).
           ("to_aquifer", "lak", BNAME), ("storage", "storage", BNAME), ("cond", "conductance", BNAME)]
    flopy.mf6.ModflowGwflak(
        gwf, pname=LAK_PNAME, boundnames=True, print_input=False, print_stage=True, print_flows=True,
        save_flows=True, stage_filerecord=f"{GWF}.lak.stg", budget_filerecord=f"{GWF}.lak.bud",
        nlakes=1,
        # packagedata: [ifno, strt, nlakeconn, boundname]
        packagedata=[[0, strt_lake, len(conn), BNAME]],
        # PITFALL: bedleak is K_bed/b_bed in 1/d. Passing K_bed (m/d) for a 10 m thick bed makes
        # C 10x too large (tested steady closed lake: stage 11.888 vs 12.252 m). "NONE" (deprecated,
        # warning) = 3e30 = no bed: C from the aquifer half-cell only.
        # Vertical C = A / (1/bedleak + (0.5*thk)/K33)  (tested: 975.6 m2/d per 100 x 100 m cell).
        connectiondata=conn,
        perioddata=pdata,
        observations={f"{GWF}.lak.obs.csv": obs},
    )
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
                           # printrecord BUDGET ALL also prints the LAK budget table every step
                           printrecord=[("BUDGET", "ALL")])

    if mode == "lkt":
        gwt = flopy.mf6.ModflowGwt(sim, modelname=GWT, save_flows=True)
        # PITFALL: create the GWF IMS first (mfsim.nam order follows creation order).
        ims_t = flopy.mf6.ModflowIms(sim, filename=f"{GWT}.ims", complexity="SIMPLE",
                                     linear_acceleration="BICGSTAB", outer_dvclose=1e-8, inner_dvclose=1e-10)
        sim.register_ims_package(ims_t, [GWT])
        # Same DIS (incl. idomain) as GWF.
        flopy.mf6.ModflowGwtdis(gwt, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC, top=TOP,
                                botm=BOTM, idomain=idomain)
        # PITFALL: the aquifer IC and the LAKE start concentration are separate inputs: GWT IC
        # strt never reaches the lake; LKT packagedata strt is the lake's own IC.
        flopy.mf6.ModflowGwtic(gwt, strt=0.0)
        flopy.mf6.ModflowGwtmst(gwt, porosity=POROSITY)
        flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
        # XT3D stays on (the MF6 default; v2.7): xt3d_off drops the cross-dispersion terms of flow oblique to
        # the grid, and copies of this line into 2-D / 3-D models were wrong (step 2b HTR01 +13 %, HTR02 +18 %,
        # MTR05 -6 %). Turn it off only for 1-D flow along a grid axis (gwe P11).
        flopy.mf6.ModflowGwtdsp(gwt, alh=10.0, ath1=1.0, diffc=0.0)
        # SSM is required as soon as GWF has any boundary package ("Flow model has boundary packages,
        # but there is no SSM package"). LAK is NOT listed in SSM: LKT carries the lake's solute.
        flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])
        lkt_pd = {0: [[0, "rainfall", 0.0], [0, "evaporation", 0.0], [0, "runoff", C_RUNOFF]]}
        flopy.mf6.ModflowGwtlkt(
            gwt, pname=LKT_PNAME,
            # PITFALL: flow_package_name must be the LAK pname (else loud error).
            flow_package_name=LAK_PNAME, boundnames=True, print_concentration=True, print_flows=True,
            save_flows=True,
            # PITFALL: the lake concentration is NOT in the GWT .ucn (idomain-0 cells / lake is not a
            # cell). Without concentration_filerecord the only lake C output is the .lst / obs.
            concentration_filerecord=f"{GWT}.lkt.ucn", budget_filerecord=f"{GWT}.lkt.bud",
            packagedata=[[0, C_LAKE0, BNAME]],
            # rainfall / runoff / ext-inflow concentrations; evaporation C = 0 removes water only
            # (solute stays and concentrates). Withdrawal leaves at the lake concentration.
            lakeperioddata=lkt_pd,
            observations={f"{GWT}.lkt.obs.csv": [("conc", "concentration", BNAME)]},
        )
        flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{GWT}.ucn", budget_filerecord=f"{GWT}.cbc",
                               saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
                               printrecord=[("BUDGET", "ALL")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)
    return sim


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="vertical", choices=["vertical", "horizontal", "transient", "lkt"])
    ap.add_argument("--ws", default="lak_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    sim = build(Path(a.ws), a.exe, a.mode)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        # PITFALL: never swallow this; the error is at the end of mfsim.lst / buff.
        raise SystemExit("MF6 failed:\n" + "\n".join(buff[-30:]))
    lak = sim.get_model(GWF).get_package(LAK_PNAME)
    stage = lak.output.stage().get_alldata()[:, 0, 0, 0]    # stage file, text "STAGE"
    print(f"mode={a.mode}  lake stage: first={stage[0]:.4f} last={stage[-1]:.4f} m")
    if a.mode == "lkt":
        c = flopy.utils.HeadFile(str(Path(a.ws) / f"{GWT}.lkt.ucn"), text="CONCENTRATION").get_alldata()
        print(f"          lake C: first={c[0].ravel()[0]:.4f} last={c[-1].ravel()[0]:.4f}")


if __name__ == "__main__":
    main()
