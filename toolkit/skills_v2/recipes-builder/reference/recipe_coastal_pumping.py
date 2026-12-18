"""Recipe: a pumping well near the coast in a variable-density aquifer (GWF + BUY + GWT, GHB sea, WEL).
Verified on MF6 6.8.1 / flopy 3.11.0. Copy and edit; do not import (the selftest does).

Problem: the buy-builder "wedge" section (confined coastal aquifer, top at sea level, 20 m thick, fresh
discharge 0.5 m2/d per m of coast, sea floor offshore). A well 100 m inland, screened in the lower 10 m,
pumps 0.2 m2/d (per m of coastline: a line of wells or a gallery) for 10 years. Answers: how far the
saltwater toe moves inland, and the salinity of the pumped water over time.

Two simulations in WS:
  WS/no_pumping  spin-up to the steady wedge (= the no-pumping limit, the buy-builder wedge)
  WS/pumping     starts from the spin-up's final heads AND concentrations, then pumps (recipes P11)

Combines: buy-builder (BUY + exchange P2, GHB sea with aux C in SSM P3/P4, hydraulic heads P6, IMS P8,
steady wedge P10, Cr_b P11, MXITER P13), gwt-builder (TVD, SSM), gwf-builder (WEL sign P6).
Combination pitfalls: recipes SKILL.md P5, P11.

Cross-checks (written to answer.json, exit code 1 if one fails):
  1. no-pumping limit: steady (toe moved < 0.5 m over the last 20 % of the spin-up) and toe = the buy-builder
     wedge result 74.2 m (+-2 %); check_all on WS/no_pumping also runs --wedge (Glover + Pool-Carrera)
  2. salt mass balance of the pumping run: mass from gwt.ucn (C n V) at the end - at the start = GHB in - out
     - WEL out (GWT budget), <= 0.5 % of the salt moved
  3. pumped C = the WEL-rate-weighted gwt.ucn C of the screened cells, and 0 <= C <= C_sea
Check: python skills_v2/tools/check_all.py WS/no_pumping --pass "buy:--wedge 0.5 10 20 20 --cmin 0 --cmax 35"
       python skills_v2/tools/check_all.py WS/pumping --pass "buy:--cmin 0 --cmax 35"

Units: m, d, C in kg/m3 TDS (seawater 35, rho 1024.5). Run: python recipe_coastal_pumping.py --ws WS --exe MF6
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
from mf6_read import budget_term, pumped_concentration  # noqa: E402

# ---------------------------------------------------------------- inputs (buy-builder WEDGE)
DENSEREF, DRHODC, C_SEA = 1000.0, 0.7, 35.0    # buy P1: kg/m3 TDS -> rho_sea 1024.5
B, L_LAND, L_SEA, DX, DZ = 20.0, 200.0, 20.0, 2.0, 0.5
K, N, Q_IN = 10.0, 0.3, 0.5                    # m/d, -, m2/d fresh discharge per m of coast
ALPHA_L, ALPHA_T, DIFFC = 0.1, 0.01, 1e-4
SPIN = (5475.0, 548)                           # buy P10: steady by ~4000 d (10-d steps: Cr_b 16, P11)
PUMP = (3650.0, 365)
WELL_X, WELL_SCREEN, Q_WELL = 100.0, (-10.0, -20.0), -0.2  # m inland of the coast, z top/bottom, m2/d (< 0 pumps)
TOE_REF = 74.2                                 # buy-builder wedge toe (details.md: 74.18-74.25 m)
SIM, GWF, GWT = "sim", "flow", "trans"
CHECK_ALL_ARGS = {"no_pumping": ["--pass", f"buy:--wedge {Q_IN:g} {K:g} {B:g} {L_SEA:g} --cmin 0 --cmax {C_SEA:g}"],
                  "pumping": ["--pass", f"buy:--cmin 0 --cmax {C_SEA:g}"]}


def dims():
    return int(round((L_SEA + L_LAND) / DX)), int(round(B / DZ))


def ims(sim, name):
    # buy P8: rclose small against the cell flows; buy P16: BICGSTAB; buy P13: never MXITER > 1.
    return flopy.mf6.ModflowIms(sim, filename=f"{name}.ims", complexity="MODERATE", outer_dvclose=1e-8,
                                outer_maximum=200, inner_dvclose=1e-9, inner_maximum=300, rcloserecord=1e-6,
                                linear_acceleration="BICGSTAB")


def well_cells():
    ncol, nlay = dims()
    j = int((L_SEA + WELL_X) // DX)
    ks = [k for k in range(nlay) if -DZ * (k + 1) >= WELL_SCREEN[1] - 1e-9 and -DZ * k <= WELL_SCREEN[0] + 1e-9]
    return [(k, 0, j) for k in ks]


def build(ws, exe, pumping, strt_h=0.0, strt_c=0.0, well_aux=False, well_in_ssm=False):
    """pumping: add the well (WEL-2) and run PUMP; strt_h / strt_c: initial heads / C (arrays from the spin-up).
    well_aux / well_in_ssm exist only for the pitfall tests (details.md Notes: a check_buy false alarm)."""
    sim = flopy.mf6.MFSimulation(sim_name=SIM, sim_ws=str(ws), exe_name=exe)
    per = PUMP if pumping else SPIN
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(per[0], per[1], 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname=GWF, save_flows=True)
    sim.register_ims_package(ims(sim, GWF), [GWF])     # buy P18: GWF IMS first
    tr = flopy.mf6.ModflowGwt(sim, modelname=GWT, save_flows=True)
    sim.register_ims_package(ims(sim, GWT), [GWT])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=GWF, exgmnameb=GWT)    # buy P2
    ncol, nlay = dims()
    dis = dict(nlay=nlay, nrow=1, ncol=ncol, delr=DX, delc=1.0, top=0.0, botm=[-DZ * (k + 1) for k in range(nlay)])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=strt_h)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K, save_specific_discharge=True)
    # buy P1/P15: modelname = the coupled GWT model, aux name = the GHB/SSM aux.
    flopy.mf6.ModflowGwfbuy(gwf, denseref=DENSEREF, nrhospecies=1, packagedata=[(0, DRHODC, 0.0, GWT, "CONCENTRATION")],
                            density_filerecord=f"{GWF}.rho", pname="BUY")
    nsea = int(round(L_SEA / DX))
    # buy P4/P6: sea = GHB at sea level at every depth with aux C (its density); sea floor + seaward face.
    ghb = [[(0, 0, j), 0.0, K * DX / (0.5 * DZ), C_SEA] for j in range(nsea)]
    ghb += [[(k, 0, 0), 0.0, K * DZ / (0.5 * DX), C_SEA] for k in range(1, nlay)]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, auxiliary=["CONCENTRATION"], pname="GHB-1")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(k, 0, ncol - 1), Q_IN / nlay, 0.0] for k in range(nlay)],
                            auxiliary=["CONCENTRATION"], pname="WEL-1")
    sources = [("GHB-1", "AUX", "CONCENTRATION"), ("WEL-1", "AUX", "CONCENTRATION")]
    if pumping:
        wc = well_cells()
        # NOTE (details.md Notes): a pumping-only well needs no aux and no SSM entry (water leaves at the cell C).
        # Copying the fresh-inflow WEL with its aux column but leaving it out of SSM makes check_buy FAIL
        # ("aux column ... not in SSM") although the result is identical.
        rows = [[c, Q_WELL / len(wc)] + ([0.0] if well_aux else []) for c in wc]
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=rows, pname="WEL-2",
                                auxiliary=["CONCENTRATION"] if well_aux else None)
        if well_in_ssm:
            sources.append(("WEL-2", "AUX", "CONCENTRATION"))
    flopy.mf6.ModflowGwtdis(tr, **dis)
    # PITFALL (recipes P11): the pumping run starts from the spin-up's final C (and heads): starting from C = 0
    # (fresh) makes the "toe movement" the formation of the wedge, not the effect of the well.
    flopy.mf6.ModflowGwtic(tr, strt=strt_c)
    flopy.mf6.ModflowGwtmst(tr, porosity=N)
    flopy.mf6.ModflowGwtadv(tr, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(tr, alh=ALPHA_L, ath1=ALPHA_T, diffc=DIFFC)
    flopy.mf6.ModflowGwtssm(tr, sources=sources)       # buy P3: the sea boundary in SSM
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{GWF}.hds", budget_filerecord=f"{GWF}.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    flopy.mf6.ModflowGwtoc(tr, concentration_filerecord=f"{GWT}.ucn", budget_filerecord=f"{GWT}.cbc",
                           # save C every step: check_buy compares the .rho file with the C of the previous
                           # time step, and skips that check when C is not saved at every step
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "ALL")])
    return sim


def run(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise SystemExit(f"MF6 failed in {sim.sim_path}:\n" + "\n".join(buff[-30:]))


def toe(c_bottom):
    """Toe of the 0.5 C_sea isochlor on the base, m landward of the coastline (linear interpolation)."""
    ncol, _ = dims()
    x = (np.arange(ncol) + 0.5) * DX - L_SEA
    half = 0.5 * C_SEA
    for j in range(ncol - 1, 0, -1):          # from inland towards the sea: first cell >= half
        if c_bottom[j - 1] >= half > c_bottom[j]:
            return float(x[j - 1] + (c_bottom[j - 1] - half) / (c_bottom[j - 1] - c_bottom[j]) * DX)
    return float("nan")


def toe_series(ws):
    u = flopy.utils.HeadFile(str(Path(ws) / f"{GWT}.ucn"), text="CONCENTRATION", precision="double")
    t = np.array(u.get_times())
    return t, np.array([toe(u.get_data(totim=tt)[-1, 0, :]) for tt in t])


def build_all(ws, exe, cold_start=False, **kw):
    """Spin-up (no pumping) then the pumping run from its final state. cold_start: C16 negative control."""
    ws = Path(ws)
    s0 = build(ws / "no_pumping", exe, pumping=False)
    run(s0)
    h = flopy.utils.HeadFile(str(ws / "no_pumping" / f"{GWF}.hds")).get_data()
    c = flopy.utils.HeadFile(str(ws / "no_pumping" / f"{GWT}.ucn"), text="CONCENTRATION").get_data()
    run(build(ws / "pumping", exe, pumping=True, strt_h=h, strt_c=0.0 if cold_start else c, **kw))


def answer(ws):
    ws = Path(ws)
    t0, x0 = toe_series(ws / "no_pumping")
    t1, x1 = toe_series(ws / "pumping")
    ans = {"toe_no_pumping_m": round(float(x0[-1]), 2), "toe_m": {}, "toe_movement_m": None, "pumped_C_kg_m3": {}}
    for yr in (1, 2, 5, 10):
        k = int(np.argmin(np.abs(t1 - 365.0 * yr)))
        ans["toe_m"][f"{yr} yr"] = round(float(x1[k]), 2)
    ans["toe_movement_m"] = round(float(x1[-1] - x0[-1]), 2)
    # pumped salinity: the GWT budget is saved only at the end here, so read the series from gwt.ucn
    u = flopy.utils.HeadFile(str(ws / "pumping" / f"{GWT}.ucn"), text="CONCENTRATION", precision="double")
    wc = well_cells()
    for yr in (1, 2, 5, 10):
        tt = min(u.get_times(), key=lambda v: abs(v - 365.0 * yr))
        c = u.get_data(totim=tt)
        ans["pumped_C_kg_m3"][f"{yr} yr"] = round(float(np.mean([c[k] for k in wc])), 4)
    ans["pumped_C_end_reader_kg_m3"] = round(pumped_concentration(ws / "pumping", package="WEL-2"), 4)
    ans["pumped_fraction_seawater_end"] = round(ans["pumped_C_end_reader_kg_m3"] / C_SEA, 4)
    return ans


def cross_check(ws, ans):
    ws = Path(ws)
    res = []
    t0, x0 = toe_series(ws / "no_pumping")
    late = x0[t0 >= 0.8 * SPIN[0]]
    drift = float(late.max() - late.min())
    err = abs(x0[-1] - TOE_REF) / TOE_REF
    res.append(("no-pumping limit = buy-builder wedge (steady)", drift < 0.5 and err <= 0.02,
                f"toe {x0[-1]:.2f} m vs {TOE_REF} m ({err:.1%}); drift over the last 20 % {drift:.2f} m"))
    # 2. salt mass balance of the pumping run
    ncol, nlay = dims()
    u = flopy.utils.HeadFile(str(ws / "pumping" / f"{GWT}.ucn"), text="CONCENTRATION", precision="double")
    m_end = float((u.get_data() * N * DX * DZ).sum())
    c0 = flopy.utils.HeadFile(str(ws / "no_pumping" / f"{GWT}.ucn"), text="CONCENTRATION", precision="double").get_data()
    m_start = float((c0 * N * DX * DZ).sum())
    lst = ws / "pumping" / f"{GWT}.lst"
    ghb = budget_term(lst, "GHB", 0.0, PUMP[0], package="SSM_GHB-1")
    # pumped salt = sum over steps of WEL-2 water (gwf.cbc) x cell C (gwt.ucn): the .lst can print a 3-digit
    # exponent without "E" ("6.4601-100"), which budget_term reads as nan (details.md Notes)
    fcb = flopy.utils.CellBudgetFile(str(ws / "pumping" / f"{GWF}.cbc"), precision="double")
    tt = np.array(fcb.get_times())
    dts = np.diff(np.r_[0.0, tt])
    wel2 = 0.0
    for k, t_ in enumerate(tt):
        cc = u.get_data(totim=t_).ravel()
        for d in fcb.get_data(text="WEL", totim=t_):
            if len(d) and d["q"].sum() < 0:          # the pumping WEL-2 rows (WEL-1 injects)
                wel2 += float((d["q"] * cc[np.asarray(d["node"]) - 1]).sum()) * dts[k]
    wel1 = budget_term(lst, "WEL", 0.0, PUMP[0], package="SSM_WEL-1")
    resid = (m_end - m_start) - (ghb + wel2 + wel1)
    moved = abs(budget_term(lst, "GHB", 0.0, PUMP[0], package="SSM_GHB-1", part="in")) + abs(wel2)
    res.append(("salt mass balance (gwt.ucn mass vs GWT budget)", abs(resid) <= 5e-3 * moved,
                f"dM {m_end - m_start:.1f} kg = GHB {ghb:.1f} + WEL-2 {wel2:.1f} + WEL-1 {wel1:.2f}; residual "
                f"{resid:.2f} kg ({resid / moved:.2%} of {moved:.0f} kg moved)"))
    c_end = ans["pumped_C_kg_m3"]["10 yr"]
    ok = abs(c_end - ans["pumped_C_end_reader_kg_m3"]) <= 1e-4 + 1e-6 * c_end and 0 <= c_end <= C_SEA
    res.append(("pumped C: reader = mean of screened cells, 0 <= C <= C_sea", ok,
                f"{ans['pumped_C_end_reader_kg_m3']:.4f} vs {c_end:.4f} kg/m3"))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ws", default="recipe_coastal")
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
