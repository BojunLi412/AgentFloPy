"""Verified GWF + PRT particle-tracking template (MF6 6.6.2, flopy 3.9). Copy and edit; do not import.

Steady uniform flow in +x (CHD on the west and east columns), optional pumping well.
Units: meters and DAYS throughout. Convert every input to m and d before use.

Modes (see SKILL.md §1 Choose table):
  "point"      forward travel time from one release point         -> compare with t = L*n/q
  "capture"    column (line) of particles upgradient of a strong well -> capture-zone width
  "weaksink"   particles aimed at a weak-sink well; stopped by IZONE + ISTOPZONE
  "multilayer" 3 layers of different K; one release point at mid-depth of EACH layer

Coupling (--coupling):
  "fmi"       (default) two simulations: WS/gwf runs first, WS/prt reads its .hds/.cbc via FMI
  "exchange"  one simulation in WS: GWF (IMS) + PRT (EMS) + GWF6-PRT6 exchange, no FMI file

Run:  python prt_template.py --mode capture --ws /path/to/ws --exe /path/to/mf6
"""

from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

# ---------------------------------------------------------------- inputs (m, d)
NROW, NCOL = 201, 201            # odd, so the well sits on a cell centre
DELR, DELC = 10.0, 10.0          # m  -> domain 2010 m x 2010 m, origin at lower-left
H_LEFT, H_RIGHT = 40.0, 30.0     # m  CHD heads; ABOVE TOP in every mode (see PITFALL P5)
POROSITY = 0.25
PERLEN = 1.0                     # d, one steady period; EXTEND_TRACKING carries particles on
WELL_XY = (1005.0, 1005.0)       # m  model coordinates (x east, y NORTH, from lower-left)
Q_STRONG = -100.0                # m3/d  capture mode: half-width Q/(2 b q) = 100 m
Q_WEAK = -2.5                    # m3/d  weaksink mode: the well cell keeps an outflow face (weak sink).
                                 # PITFALL P1: 10 m3/d (2x the 5 m3/d through-flow) was still weak;
                                 # only >= 20 m3/d removed the outflow face. Test FLOW-JA-FACE, do not guess.

LAYERS = {  # mode -> (top, botm list, K per layer in m/d)
    "single": (10.0, [0.0], [10.0]),
    "multilayer": (30.0, [20.0, 10.0, 0.0], [2.0, 20.0, 2.0]),
}
GWF, PRT = "gwf", "prt"


def layer_setup(mode: str):
    return LAYERS["multilayer" if mode == "multilayer" else "single"]


def release_points(mode: str, grid) -> list[tuple]:
    """(irpt, cellid, x, y, z). cellid is DERIVED from (x, y, z) with grid.intersect."""
    top, botm, _ = layer_setup(mode)
    xw, yw = WELL_XY
    if mode == "point":
        pts = [(203.0, 1003.0, 0.5 * (top + botm[0]))]
    elif mode == "capture":
        # column release 400 m upgradient, 5 m spacing, never on a cell face
        pts = [(xw - 400.0, yw + (k + 0.5) * 5.0, 5.0) for k in range(-40, 40)]
    elif mode == "weaksink":
        pts = [(xw - 500.0, yw + dy, 5.0) for dy in (-4.0, -2.0, 0.5, 2.0, 4.0)]
    else:  # multilayer
        elev = [top] + list(botm)
        # PITFALL P4: z is an ELEVATION in model coordinates, not 0.5*top. Use the
        # mid-depth of the intended layer. MF6 checks x, y against cellid but NOT z.
        # PITFALL P5: do not use LOCAL_Z=True: z = bot + z_local*(HEAD - bot), not scaled to the
        # cell top. 0.5 in layer 3 (0-10 m, head 39) gave z = 19.5: the particle ran in layer 2.
        pts = [(203.0, 1003.0, 0.5 * (elev[k] + elev[k + 1])) for k in range(len(botm))]
    # PITFALL P16: there is no backward tracking. A point released INSIDE a well or CHD cell
    # terminates at once (istatus 5, travel time 0). Release upgradient and track forward.
    out = []
    for n, (x, y, z) in enumerate(pts):
        # PITFALL P4/P15: row 0 is the NORTH edge; y grows northward. Never hand-compute
        # (k, i, j). grid.intersect returns the cell that really contains (x, y, z).
        k, i, j = grid.intersect(x, y, z)
        out.append((n, (k, i, j), x, y, z))
    return out


def build_gwf(sim, mode: str):
    top, botm, kh = layer_setup(mode)
    nlay = len(botm)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename=f"{GWF}.ims", complexity="SIMPLE",
                               outer_dvclose=1e-8, inner_dvclose=1e-9)
    sim.register_ims_package(ims, [GWF])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC,
                            top=top, botm=botm)
    flopy.mf6.ModflowGwfic(gwf, strt=H_LEFT)
    # icelltype=0 (confined): the full cell thickness carries flow; PRT uses it too.
    k = np.array(kh)[:, None, None] * np.ones((nlay, NROW, NCOL))
    # PITFALL P11: FMI (two simulations) needs BOTH save_specific_discharge and save_saturation;
    # either one missing stops PRT with "... NOT FOUND IN BUDGET FILE".
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, save_specific_discharge=True, save_saturation=True)
    chd = [[(kk, i, 0), H_LEFT] for kk in range(nlay) for i in range(NROW)]
    chd += [[(kk, i, NCOL - 1), H_RIGHT] for kk in range(nlay) for i in range(NROW)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD-1")
    if mode in ("capture", "weaksink"):
        wcell = gwf.modelgrid.intersect(*WELL_XY, 5.0)
        q = Q_STRONG if mode == "capture" else Q_WEAK
        # PITFALL P3: list EVERY well here and in IZONE below (the old builder kept only the first).
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[wcell, q]], pname="WEL-1")
    # PITFALL P11: FMI reads DATA-SPDIS and DATA-SAT from this budget file (NPF options above).
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
                           printrecord=[("BUDGET", "ALL")])
    return gwf


def build_prt(sim, mode: str, grid, coupling: str):
    top, botm, _ = layer_setup(mode)
    nlay = len(botm)
    prt = flopy.mf6.ModflowPrt(sim, modelname=PRT)
    # PITFALL P6: PRT DIS must match GWF DIS exactly. A different botm is NOT an error:
    # PRT silently uses its own thickness to turn GWF flows into velocities.
    flopy.mf6.ModflowPrtdis(prt, nlay=nlay, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC,
                            top=top, botm=botm)
    izone = np.zeros((nlay, NROW, NCOL), dtype=int)
    if mode in ("capture", "weaksink"):
        izone[grid.intersect(*WELL_XY, 5.0)] = 1
    # PITFALL P14: porosity is required (no default). PITFALL P3: izone = 1 in EVERY well cell.
    flopy.mf6.ModflowPrtmip(prt, porosity=POROSITY, izone=izone)

    rpts = release_points(mode, grid)
    stops = {}
    if mode in ("capture", "weaksink"):
        # PITFALL P1: by default particles pass THROUGH a weak-sink well.
        # PITFALL P2: IZONE alone does nothing; ISTOPZONE must name the zone
        # (or use stop_at_weak_sink=True, which stops at every weak sink).
        stops = dict(istopzone=1)
    flopy.mf6.ModflowPrtprp(
        prt, pname="prp1", filename=f"{PRT}.prp", nreleasepts=len(rpts), packagedata=rpts,
        perioddata={0: ["FIRST"]},
        exit_solve_tolerance=1e-5,  # optional in 6.6.2 (omitted: same 8985 d); keep it explicit
        # PITFALL P7: without EXTEND_TRACKING particles stop at the end of the last
        # time step (here 1 d) with no error (istatus 10). Needs a steady last period.
        extend_tracking=True,
        **stops,
    )
    flopy.mf6.ModflowPrtoc(
        prt, budget_filerecord=f"{PRT}.cbc",
        track_filerecord=f"{PRT}.trk", trackcsv_filerecord=f"{PRT}.trk.csv",
        # PITFALL P8: pick events explicitly. release+exit+terminate gives pathline
        # vertices at every cell face plus end points. CSV and binary hold the same records.
        track_release=True, track_exit=True, track_terminate=True,
        saverecord=[("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    if coupling == "fmi":
        # PITFALL P10: FMI paths are relative to the PRT sim_ws, not to the python cwd.
        flopy.mf6.ModflowPrtfmi(prt, packagedata=[
            ("GWFHEAD", f"../gwf/{GWF}.hds"),
            ("GWFBUDGET", f"../gwf/{GWF}.cbc"),
            ("GWFGRID", f"../gwf/{GWF}.dis.grb"),
        ])
    # PITFALL P12: PRT is solved by EMS, never IMS. PITFALL P13: in one simulation the
    # GWF IMS must be created (listed in mfsim.nam) BEFORE this EMS.
    ems = flopy.mf6.ModflowEms(sim, filename=f"{PRT}.ems")
    sim.register_solution_package(ems, [PRT])
    return prt


def new_sim(ws: Path, exe: str):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(PERLEN, 1, 1.0)])
    return sim


def run(sim) -> None:
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        # PITFALL: never swallow this; the error is at the end of mfsim.lst / buff.
        raise SystemExit(f"MF6 failed in {sim.sim_path}:\n" + "\n".join(buff[-30:]))


def build_and_run(ws: Path, exe: str, mode: str, coupling: str) -> Path:
    """Returns the PRT workspace."""
    if coupling == "exchange":
        sim = new_sim(ws, exe)
        gwf = build_gwf(sim, mode)
        build_prt(sim, mode, gwf.modelgrid, coupling)
        flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea=GWF, exgmnameb=PRT)
        run(sim)
        return ws
    fsim = new_sim(ws / "gwf", exe)
    gwf = build_gwf(fsim, mode)
    run(fsim)  # flow must exist before PRT starts
    psim = new_sim(ws / "prt", exe)
    build_prt(psim, mode, gwf.modelgrid, coupling)
    run(psim)
    return ws / "prt"


def read_tracks(prt_ws: Path) -> np.ndarray:
    """All track records. T is ABSOLUTE simulation time: travel time = t - trelease."""
    return np.genfromtxt(prt_ws / f"{PRT}.trk.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")


def read_tracks_bin(prt_ws: Path) -> np.ndarray:
    """Binary track file: dtype comes from the .trk.hdr written next to it (flopy 3.9 has no PRT reader)."""
    names, fmts = (prt_ws / f"{PRT}.trk.hdr").read_text().split()[:2]
    return np.fromfile(prt_ws / f"{PRT}.trk", dtype=np.dtype(list(zip(names.split(","), fmts.split(",")))))


def endpoints(trk: np.ndarray) -> np.ndarray:
    # PITFALL P8: ireason 3 = terminated. One particle = (iprp, irpt, trelease), not irpt alone.
    return trk[trk["ireason"] == 3]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="point", choices=["point", "capture", "weaksink", "multilayer"])
    ap.add_argument("--coupling", default="fmi", choices=["fmi", "exchange"])
    ap.add_argument("--ws", default="prt_ws")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    prt_ws = build_and_run(Path(a.ws), a.exe, a.mode, a.coupling)
    trk, trb = read_tracks(prt_ws), read_tracks_bin(prt_ws)
    assert len(trk) == len(trb) and np.allclose(trk["t"], trb["t"]) and np.allclose(trk["x"], trb["x"])
    ep = endpoints(trk)
    tt = ep["t"] - ep["trelease"]
    print(f"mode={a.mode} coupling={a.coupling} particles={len(ep)} "
          f"travel time d: min={tt.min():.4g} max={tt.max():.4g}  istatus={sorted(set(ep['istatus']))}")


if __name__ == "__main__":
    main()
