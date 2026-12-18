"""Recipe: a plume from recharge-borne leachate, a weak-sink supply well, particles from the plume area
(GWF + RCH + WEL + GWT (exchange, one simulation) + PRT (FMI, second simulation)).
Verified on MF6 6.8.1 / flopy 3.11.0. Copy and edit; do not import (the selftest does).

Problem: uniform regional flow (+x); a landfill (5 x 3 cells) leaks recharge at C = 100 g/m3; a small
supply well (2 m3/d) 200 m downgradient on the plume axis. Answers: the fraction of the plume captured by
the well, particle travel times, and the concentration of the pumped water.

Layout (prt-builder default: FMI): WS/gwf = GWF + GWT (GWF6-GWT6 exchange), WS/prt = PRT reading
../gwf/gwf.hds|cbc|dis.grb. Both simulations use the SAME TDIS (recipes P14).

Combines: gwf-builder (CHD flow field, RCH, WEL P6), gwt-builder (RCH aux + SSM P1, TVD P3, Pe/Courant P4),
prt-builder (FMI P10/P11, stop zone P1/P2/P3, release z P4, extend_tracking P7, t - trelease P8).
Combination pitfalls: recipes SKILL.md P5, P8, P14.

Cross-checks (written to answer.json, exit code 1 if one fails):
  1. capture vs mass flux: f_mass = C_well |Q| / (R A C_src) (GWT, late time) = f_part x w, where f_part =
     share of the particles released uniformly over the source that end in the well cell (stop zone), and
     w = |Q| / (water inflow to the well cell) is the weak-sink fraction (the cell keeps only w of what
     enters it; recipes P8). |f_mass / (f_part w) - 1| <= 10 %
  2. pumped C: WEL cell concentration (gwt.ucn) = pumped_concentration (SSM mass / water), <= 1e-6
  3. plume mass balance at the end: source mass in = mass stored (C x n x V from gwt.ucn) + mass out by CHD
     and WEL (GWT budget), <= 0.5 %
Check: python skills_v2/tools/check_all.py WS --pass "prt:--well 305 205" --pass "gwt:--cmin 0 --cmax 100"

Units: m, d, m3/d, g/m3. Run: python recipe_plume_capture_prt.py --ws WS --exe MF6
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import flopy
import numpy as np


def _tools() -> Path:
    env = os.environ.get("MF6_READ_DIR")
    cands = ([Path(env)] if env else []) + [p / "skills_v2" / "tools" for b in (Path(__file__).resolve(), Path.cwd())
                                            for p in (b, *b.parents)] + [Path(__file__).resolve().parents[2] / "tools"]
    for c in cands:
        if (c / "mf6_read.py").is_file():
            return c
    raise SystemExit("mf6_read.py not found: set MF6_READ_DIR=<repo>/skills_v2/tools")


sys.path.insert(0, str(_tools()))
from mf6_read import budget_term, icell, particles_ending_in, pumped_concentration, value_at  # noqa: E402

# ---------------------------------------------------------------- inputs (m, d, g/m3)
NROW, NCOL, D = 41, 61, 10.0                   # 610 m x 410 m, 10 m cells, 1 layer
TOP, BOT, K, POROSITY = 10.0, 0.0, 10.0, 0.25  # confined 10 m aquifer
H_W, H_E = 12.0, 10.0                          # CHD west / east -> q = K i = 0.0333 m/d, v = 0.133 m/d
ALPHA_L, ALPHA_T = 0.5, 0.05                   # m (grid Pe = 10 m / 0.5 m = 20: TVD, a stated limit)
SRC_X, SRC_Y = (80.0, 130.0), (190.0, 220.0)   # landfill footprint (5 x 3 cells)
R_SRC, C_SRC = 0.0005, 100.0                   # leachate recharge m/d and its concentration
R_BG = 0.0                                     # background recharge (C = 0) elsewhere
WELL_XY, Q_WELL = (305.0, 205.0), -2.0         # supply well on the plume axis; NEGATIVE = pumping
PERLEN, NSTP = 6000.0, 120                     # steady flow; transport to (near) steady state
NP_SIDE = 10                                   # particles per cell side in the source (100 per cell)
SIM, GWF, GWT, PRT = "sim", "gwf", "gwt", "prt"
CHECK_ALL_ARGS = ["--pass", f"prt:--well {WELL_XY[0]:g} {WELL_XY[1]:g}", "--pass", f"gwt:--cmin 0 --cmax {C_SRC:g}"]


def grid_dis():
    return dict(nlay=1, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=TOP, botm=BOT)


def tdis(sim, perioddata=None):
    # PITFALL (recipes P14): the PRT simulation gets the SAME TDIS as the flow simulation it reads by FMI.
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=perioddata or [(PERLEN, NSTP, 1.0)])


def source_cells(mg):
    xc, yc = mg.xcellcenters, mg.ycellcenters
    m = (xc > SRC_X[0]) & (xc < SRC_X[1]) & (yc > SRC_Y[0]) & (yc < SRC_Y[1])
    return [(0, int(i), int(j)) for i, j in zip(*np.nonzero(m))]


def build_flow(ws, exe):
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    tdis(sim)
    ims = flopy.mf6.ModflowIms(sim, filename=f"{GWF}.ims", complexity="SIMPLE", outer_dvclose=1e-8,
                               inner_dvclose=1e-10, rcloserecord=1e-8)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    sim.register_ims_package(ims, [GWF])
    flopy.mf6.ModflowGwfdis(gwf, **grid_dis())
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    # PITFALL (prt P11, gwt P11): FMI and the GWT exchange need save_specific_discharge AND save_saturation.
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True, save_saturation=True)
    chd = [[(0, i, 0), H_W, 0.0] for i in range(NROW)] + [[(0, i, NCOL - 1), H_E, 0.0] for i in range(NROW)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    mg = gwf.modelgrid
    src = set(source_cells(mg))
    rch = [[(0, i, j), R_SRC if (0, i, j) in src else R_BG, C_SRC if (0, i, j) in src else 0.0]
           for i in range(NROW) for j in range(1, NCOL - 1) if (0, i, j) in src or R_BG > 0]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, auxiliary=["CONCENTRATION"], pname="RCH-1")
    wcell = mg.intersect(*WELL_XY, 5.0)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[wcell, Q_WELL]], pname="WEL-1")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    # ---------------------------------------------------------- GWT in the same simulation (exchange)
    imt = flopy.mf6.ModflowIms(sim, filename=f"{GWT}.ims", complexity="MODERATE", outer_maximum=100,
                               outer_dvclose=1e-8, inner_dvclose=1e-10, linear_acceleration="BICGSTAB")
    gwt = flopy.mf6.ModflowGwt(sim, modelname=GWT, save_flows=True)
    sim.register_ims_package(imt, [GWT])               # after the GWF IMS (gwt P10)
    flopy.mf6.ModflowGwtdis(gwt, **grid_dis())
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POROSITY)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=ALPHA_L, ath1=ALPHA_T, diffc=0.0)
    # PITFALL (gwt P1): the leachate recharge enters only through SSM (pname + aux name must match).
    # The pumping WEL needs no entry (it removes water at the cell C).
    flopy.mf6.ModflowGwtssm(gwt, sources=[("RCH-1", "AUX", "CONCENTRATION"), ("CHD-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord=f"{GWT}.ucn", budget_filerecord=f"{GWT}.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)
    return sim


def release_points(mg):
    pts = []
    for (k, i, j) in source_cells(mg):
        x0, y0 = mg.xcellcenters[i, j] - D / 2, mg.ycellcenters[i, j] - D / 2
        for a in range(NP_SIDE):
            for b in range(NP_SIDE):
                x, y = x0 + (a + 0.5) * D / NP_SIDE, y0 + (b + 0.5) * D / NP_SIDE
                # PITFALL (prt P4/P15): z is an elevation (mid-layer); cellid from intersect.
                pts.append((len(pts), mg.intersect(x, y, 0.5 * (TOP + BOT)), x, y, 0.5 * (TOP + BOT)))
    return pts


def build_prt(ws, exe, mg, stop_zone=True, perioddata=None):
    """stop_zone / perioddata exist only for the selftest negative controls."""
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    tdis(sim, perioddata)
    prt = flopy.mf6.ModflowPrt(sim, modelname=PRT)
    flopy.mf6.ModflowPrtdis(prt, **grid_dis())          # prt P6: the same DIS
    izone = np.zeros((1, NROW, NCOL), dtype=int)
    izone[mg.intersect(*WELL_XY, 5.0)] = 1             # prt P3: izone 1 in EVERY well cell
    flopy.mf6.ModflowPrtmip(prt, porosity=POROSITY, izone=izone)
    rp = release_points(mg)
    # PITFALL (prt P1/P2): particles pass through a weak-sink well unless istopzone names its zone.
    # PITFALL (recipes P8): with the stop zone EVERY particle entering the well cell counts as captured, but the
    # weak sink keeps only w = |Q| / inflow of that water: the particle share is an upper bound.
    flopy.mf6.ModflowPrtprp(prt, pname="prp1", filename=f"{PRT}.prp", nreleasepts=len(rp), packagedata=rp,
                            perioddata={0: ["FIRST"]}, exit_solve_tolerance=1e-5, extend_tracking=True,
                            **(dict(istopzone=1) if stop_zone else {}))
    flopy.mf6.ModflowPrtoc(prt, budget_filerecord=f"{PRT}.cbc", track_filerecord=f"{PRT}.trk",
                           trackcsv_filerecord=f"{PRT}.trk.csv", track_release=True, track_exit=True,
                           track_terminate=True, saverecord=[("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    # PITFALL (prt P10): FMI paths relative to the PRT sim_ws.
    flopy.mf6.ModflowPrtfmi(prt, packagedata=[("GWFHEAD", f"../gwf/{GWF}.hds"), ("GWFBUDGET", f"../gwf/{GWF}.cbc"),
                                              ("GWFGRID", f"../gwf/{GWF}.dis.grb")])
    ems = flopy.mf6.ModflowEms(sim, filename=f"{PRT}.ems")       # prt P12: EMS, not IMS
    sim.register_solution_package(ems, [PRT])
    return sim


def run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise SystemExit(f"MF6 failed in {sim.sim_path}:\n" + "\n".join(buff[-30:]))


def build_all(ws, exe, **prt_kw):
    ws = Path(ws)
    fsim = build_flow(ws / "gwf", exe)
    run(fsim)                                        # flow (and transport) must exist before PRT
    run(build_prt(ws / "prt", exe, fsim.get_model(GWF).modelgrid, **prt_kw))


def weak_sink_fraction(ws):
    """w = |Q| / total water inflow to the well cell (FLOW-JA-FACE inflows + RCH there)."""
    ws = Path(ws)
    grb = ws / "gwf" / f"{GWF}.dis.grb"
    n = icell(grb, *WELL_XY, layer=0)                 # 1-based node
    cbc = flopy.utils.CellBudgetFile(str(ws / "gwf" / f"{GWF}.cbc"), precision="double")
    fja = cbc.get_data(text="FLOW-JA-FACE")[-1]
    ia = flopy.mf6.utils.MfGrdFile(str(grb)).ia
    q = np.asarray(fja).ravel()[ia[n - 1] + 1:ia[n]]   # skip the diagonal
    inflow = q[q > 0].sum()
    return abs(Q_WELL) / inflow, inflow


def answer(ws):
    ws = Path(ws)
    trk = np.genfromtxt(ws / "prt" / f"{PRT}.trk.csv", delimiter=",", names=True)
    ep = trk[trk["ireason"] == 3]                    # prt P8: end points
    grb = ws / "gwf" / f"{GWF}.dis.grb"
    wnode = icell(grb, *WELL_XY, layer=0)
    inwell = ep["icell"] == wnode
    tt = (ep["t"] - ep["trelease"])[inwell]
    f_part = particles_ending_in(ws / "prt" / f"{PRT}.trk.csv", [wnode]) / len(ep)
    w, qin = weak_sink_fraction(ws)
    cw = pumped_concentration(ws / "gwf", package="WEL-1")
    n_src = len(source_cells(flopy.mf6.utils.MfGrdFile(str(grb)).modelgrid))
    f_mass = cw * abs(Q_WELL) / (R_SRC * n_src * D * D * C_SRC)
    return {"particles": int(len(ep)), "particles_in_well": int(inwell.sum()),
            "fraction_particles_captured": round(float(f_part), 4),
            "weak_sink_fraction_w": round(float(w), 4), "well_cell_inflow_m3_d": round(float(qin), 4),
            "fraction_plume_mass_captured": round(float(f_mass), 4),
            "travel_time_to_well_d": {"min": round(float(tt.min()), 1), "median": round(float(np.median(tt)), 1),
                                      "max": round(float(tt.max()), 1)} if inwell.any() else None,
            "pumped_C_g_m3": round(float(cw), 4)}


def cross_check(ws, ans):
    ws = Path(ws)
    res = []
    est = ans["fraction_particles_captured"] * ans["weak_sink_fraction_w"]
    rel = ans["fraction_plume_mass_captured"] / est - 1 if est > 0 else float("inf")
    res.append(("capture: GWT mass fraction = particle fraction x weak-sink fraction", abs(rel) <= 0.10,
                f"f_mass {ans['fraction_plume_mass_captured']:.4f} vs f_part {ans['fraction_particles_captured']:.4f}"
                f" x w {ans['weak_sink_fraction_w']:.4f} = {est:.4f} ({rel:+.1%})"))
    grb = ws / "gwf" / f"{GWF}.dis.grb"
    cell = value_at(ws / "gwf" / f"{GWT}.ucn", grb, *WELL_XY, text="CONCENTRATION", layer=0)
    res.append(("pumped C = well-cell C", abs(cell - ans["pumped_C_g_m3"]) <= 1e-6 * max(cell, 1.0) + 1e-4,
                f"cell {cell:.4f} vs pumped {ans['pumped_C_g_m3']:.4f} g/m3"))
    # 3. mass balance from the concentration field
    lst = ws / "gwf" / f"{GWT}.lst"
    m_in = budget_term(lst, "RCH", 0.0, PERLEN, package="SSM_RCH-1")
    m_chd = budget_term(lst, "CHD", 0.0, PERLEN, package="SSM_CHD-1")
    m_wel = budget_term(lst, "WEL", 0.0, PERLEN, package="SSM_WEL-1")
    c = flopy.utils.HeadFile(str(ws / "gwf" / f"{GWT}.ucn"), text="CONCENTRATION").get_data()
    stored = float((c * POROSITY * D * D * (TOP - BOT)).sum())
    resid = m_in + m_chd + m_wel - stored
    res.append(("plume mass balance (stored mass from gwt.ucn)", abs(resid) <= 5e-3 * m_in,
                f"in {m_in:.0f} g, out CHD {-m_chd:.0f} + WEL {-m_wel:.0f}, stored {stored:.0f} g; "
                f"residual {resid:.1f} g ({resid / m_in:.2%})"))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ws", default="recipe_plume_capture")
    ap.add_argument("--exe", default="mf6")
    a = ap.parse_args()
    ws = Path(a.ws)
    build_all(ws, a.exe)
    ans = answer(ws)
    cc = cross_check(ws, ans)
    ans["cross_checks"] = [{"name": n, "pass": bool(ok), "info": i} for n, ok, i in cc]
    (ws / "answer.json").write_text(json.dumps(ans, indent=2))
    print(json.dumps(ans, indent=2))
    for n, ok, i in cc:
        print(f"[{'PASS' if ok else 'FAIL'}] {n}: {i}")
    sys.exit(0 if all(ok for _, ok, _ in cc) else 1)


if __name__ == "__main__":
    main()
