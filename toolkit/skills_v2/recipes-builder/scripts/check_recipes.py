"""Composition checks for MODFLOW 6 models that combine several packages and models. Exit code 1 on any FAIL.

    python skills_v2/recipes-builder/scripts/check_recipes.py WS [--only-ws]

WS is a simulation folder or a folder holding several simulations (searched 3 levels deep, as check_all);
--only-ws checks the simulation in WS only (how check_all calls it: registry key "recipes").
Run it AFTER `python skills_v2/tools/check_all.py WS`: check_all checks every package on its own; these
checks look at how the packages and models were put together, the errors check_all does not see
(recipes-builder SKILL.md pitfalls, tested numbers in details.md):

  1. transport counterparts (P1, P2): every SFR / LAK / MAW / UZF package of a GWF model has exactly ONE
     SFT / LKT / MWT / UZT in each coupled GWT model (SFE / LKE / MWE / UZE in GWE) whose FLOW_PACKAGE_NAME
     (or pname) is that package, or an SSM entry naming it. Two counterparts on one flow package (a copied
     block) FAIL, and so does a flow package with none. A MAW without one passes only if it never injects
     and never has cross-flow (water then leaves at the cell C).
  2. rain on a lake (P3): RCH or EVT in a cell under a VERTICAL lake connection. MF6 6.8.1 drops it
     silently (tested RCH 2955 of 3000 m3/d applied): put rain on the lake as LAK RAINFALL. FAIL when that
     lake has no LAK RAINFALL (EVAPORATION for EVT): the rain is lost; INFO when it has (dropped, not doubled).
  3. MVR receivers (P4, WARN): an SFR reach fed by a LAK outlet or another SFR reach through MVR that also has
     an INFLOW (often the template default left on the first reach of the chain).
  4. GWT porosity vs STO sy (P6, WARN): where the water table moves through a cell (0 < saturation < 1 and
     changing, from DATA-SAT), GWT rebuilds the old water volume from the GWF storage flow, so MST porosity
     should equal STO sy; else the concentrations hold more (or less) mass than the GWT budget says entered.
     A WARN: a problem may give both values (they are different physical quantities).
  5. PRT stop zones (P8, prt P1-P3): every extracting WEL cell and MAW connection cell of the flow model
     a PRT model reads (exchange or FMI) is in a zone named by a PRP istopzone (or stop_at_weak_sink).
  6. grids (gwt P7, gwe P8): every GWT/GWE model of a simulation has the same DIS as its GWF model.
"""

from __future__ import annotations

import argparse
import re
import sys
import warnings
from pathlib import Path

import flopy
import numpy as np

TOOLS = Path(__file__).resolve().parents[2] / "tools"
sys.path.insert(0, str(TOOLS))
from check_all import block_rows, find_sims, load_sim  # noqa: E402

warnings.filterwarnings("ignore")
COUNTERPART = {"SFR6": {"GWT6": "SFT6", "GWE6": "SFE6"}, "LAK6": {"GWT6": "LKT6", "GWE6": "LKE6"},
               "MAW6": {"GWT6": "MWT6", "GWE6": "MWE6"}, "UZF6": {"GWT6": "UZT6", "GWE6": "UZE6"}}
RES: list[tuple[str, str, str]] = []


def say(status, name, info=""):
    RES.append((status, name, info))
    print(f"[{status}] {name}  {info}".rstrip())


def opt(pkg, key):
    m = re.search(rf"^\s*{key}\s+(\S+)", pkg.text(), re.I | re.M)
    return m.group(1).strip("'\"") if m else None


def fileout(pkg, key):
    m = re.search(rf"^\s*{key}\s+FILEOUT\s+(\S+)", pkg.text(), re.I | re.M)
    return pkg.fname.parent / m.group(1).strip("'\"") if m else None


def coupled(sim, gwf, mtype):
    return [sim.models[m2] for et, _, m1, m2 in sim.exchanges
            if et == f"GWF6-{mtype}" and m1 == gwf.name.upper() and m2 in sim.models]


def loadsim(ws, only):
    return flopy.mf6.MFSimulation.load(sim_ws=str(ws), load_only=only, verbosity_level=0)


# ------------------------------------------------------------------------------------------------ 1
def maw_extract_only(pkg):
    """True if the MAW never injects and no connection ever carries water from the well to the aquifer."""
    bud = fileout(pkg, "BUDGET")
    if bud is None or not bud.exists():
        return None
    cb = flopy.utils.CellBudgetFile(str(bud), precision="double")
    rate = cb.get_data(text="RATE")
    gwf = cb.get_data(text="GWF")
    big = max((float(np.max(np.abs(g["q"]))) for g in gwf if len(g)), default=0.0)
    tol = 1e-6 * max(big, 1e-12)
    inj = max((float(np.max(r["q"])) for r in rate if len(r)), default=0.0)
    xflow = min((float(np.min(g["q"])) for g in gwf if len(g)), default=0.0)
    return inj <= tol and xflow >= -tol


def check_counterparts(sim, gwf):
    for ftype, by_model in COUNTERPART.items():
        for p in gwf.pkgs(ftype):
            for mtype, ct in by_model.items():
                for t in coupled(sim, gwf, mtype):
                    hits = [q for q in t.pkgs(ct) if (opt(q, "FLOW_PACKAGE_NAME") or q.pname).upper() == p.pname]
                    ssm = [r for s in t.pkgs("SSM6") for r in block_rows(s.text(), "sources")
                           if r and r[0].upper() == p.pname]
                    name = f"{t.name}: {p.pname} has one {ct[:-1]} (or SSM entry)"
                    if len(hits) > 1:
                        say("FAIL", name, f"{len(hits)} packages {[q.pname for q in hits]} name FLOW_PACKAGE_NAME "
                                          f"{p.pname}: a copied block? the other flow package has none (P2)")
                    elif hits:
                        say("PASS", name, f"{hits[0].pname}")
                    elif ssm:
                        say("PASS", name, f"SSM entry only (a MAW with several connections needs {ct[:-1]}, maw P11)")
                    elif ftype == "MAW6" and maw_extract_only(p):
                        say("PASS", name, "no counterpart, but the well only extracts and has no cross-flow "
                                          "(water leaves at the cell value; check_maw still FAILs this, P1)")
                    else:
                        say("FAIL", name, f"none: its water enters the aquifer at {'0 C' if mtype == 'GWE6' else 'C = 0'}"
                                          " or is solute-free (P1)")
    # counterparts that name a flow package that does not exist (MF6 stops for most; report it plainly)
    for ftype, by_model in COUNTERPART.items():
        names = {p.pname for p in gwf.pkgs(ftype)}
        for mtype, ct in by_model.items():
            for t in coupled(sim, gwf, mtype):
                for q in t.pkgs(ct):
                    fp = (opt(q, "FLOW_PACKAGE_NAME") or q.pname).upper()
                    if fp not in names:
                        say("FAIL", f"{t.name}: {q.pname} names an existing {ftype[:-1]} package",
                            f"FLOW_PACKAGE_NAME {fp} not in {sorted(names)}")


# ------------------------------------------------------------------------------------------------ 2
def check_rain_on_lake(sim, gwf):
    if not gwf.pkgs("LAK6") or not (gwf.pkgs("RCH6") or gwf.pkgs("EVT6")):
        return
    s = loadsim(sim.ws, ["dis", "lak", "rch", "evt"])
    m = s.get_model(gwf.name)
    lakecells, lake_of = set(), {}
    for lk in [p for p in m.packagelist if p.package_type == "lak"]:
        cd = lk.connectiondata.get_data()
        idf = next((f for f in ("ifno", "lakeno") if f in cd.dtype.names), cd.dtype.names[0])
        for r in cd:
            if str(r["claktype"]).lower() == "vertical":
                c = tuple(int(v) for v in r["cellid"])
                lakecells.add(c)
                lake_of[c] = (lk.package_name.upper(), int(r[idf]) + 1)     # flopy: 0-based lake number
    # lakes that get rain / evaporation from LAK itself (any nonzero or time-series value in a PERIOD block)
    given = {"RAINFALL": set(), "EVAPORATION": set()}
    for p in gwf.pkgs("LAK6"):
        for r in block_rows(p.text(), "period"):
            if len(r) >= 3 and r[1].upper() in given and r[0].isdigit():
                try:
                    nz = float(r[2]) != 0.0
                except ValueError:
                    nz = True                                              # a time-series name
                if nz:
                    given[r[1].upper()].add((p.pname, int(r[0])))
    bad = {}
    nper = s.tdis.nper.get_data()
    for p in m.packagelist:
        if p.package_type not in ("rcha", "rch", "evta", "evt"):
            continue
        for kper in range(nper):
            if p.package_type in ("rcha", "evta"):
                arr = (p.recharge if p.package_type == "rcha" else p.rate).get_data(kper)
                if arr is None:
                    continue
                vals = {c: float(np.asarray(arr)[c[1], c[2]]) for c in lakecells}
            else:
                spd = p.stress_period_data.get_data(kper)
                if spd is None:
                    continue
                col = "q" if p.package_type == "rch" else "rate"
                vals = {tuple(int(v) for v in r["cellid"]): float(r[col] if col in r.dtype.names else r[2])
                        for r in spd if tuple(int(v) for v in r["cellid"]) in lakecells}
            nz = {c: v for c, v in vals.items() if v != 0.0}
            if nz:
                bad.setdefault(p.package_name.upper(), set()).update(nz)
    if bad:
        for pn, cells in bad.items():
            key = "EVAPORATION" if pn.startswith("EVT") else "RAINFALL"
            lost = sorted(c for c in cells if lake_of.get(c) not in given[key])
            if lost:
                say("FAIL", f"no {pn} in cells under a VERTICAL lake connection",
                    f"{len(cells)} lake cells get {pn} and their lake has no LAK {key}: MF6 6.8.1 drops it there, so "
                    f"the lake gets none; give rain/ET to the lake as LAK RAINFALL/EVAPORATION (P3)")
            else:
                # bench MPK08: RCHA everywhere + LAK RAINFALL/EVAPORATION; the RCH under the lake is dropped, not
                # double counted, so the model is right (P3: 2955 of 3000 m3/d applied, same as masked)
                say("INFO", f"no {pn} in cells under a VERTICAL lake connection",
                    f"{len(cells)} lake cells get {pn}; MF6 6.8.1 drops it there (no double count) and the lake gets "
                    f"LAK {key} (P3)")
    else:
        say("PASS", "no RCH/EVT in cells under a VERTICAL lake connection", f"{len(lakecells)} lake cells")


# ------------------------------------------------------------------------------------------------ 3
def check_mvr_inflow(sim, gwf):
    mvr = gwf.pkgs("MVR6")
    if not mvr:
        return
    # only receivers that continue another water body (a LAK outlet or an SFR reach / diversion): there an
    # INFLOW is usually a leftover; lateral providers (WEL, DRN, UZF, MAW) feed reaches that may have INFLOW
    recv = {}
    for r in block_rows(mvr[0].text(), "period"):
        prov = [p for p in gwf.packages if len(r) >= 6 and p.pname == r[0].upper()]
        if prov and prov[0].ftype in ("LAK6", "SFR6"):
            recv.setdefault(r[2].upper(), set()).add(int(r[3]))
    hit = []
    for p in gwf.pkgs("SFR6"):
        for r in block_rows(p.text(), "period"):
            if len(r) >= 3 and r[1].upper() == "INFLOW" and r[0].isdigit() and float(r[2]) != 0.0 \
                    and int(r[0]) in recv.get(p.pname, set()):
                hit.append(f"{p.pname} reach {r[0]} INFLOW {r[2]}")
    if hit:
        say("WARN", "SFR reaches fed by MVR have no INFLOW", f"{sorted(set(hit))}: intended? (P4, sfr P5)")
    else:
        say("PASS", "SFR reaches fed by MVR have no INFLOW", "")


# ------------------------------------------------------------------------------------------------ 4
def convertible(gwf) -> bool:
    """False only when NPF ICELLTYPE is given and every value read is 0 (all cells confined)."""
    vals, on = [], False
    for p in gwf.pkgs("NPF6"):
        for r in block_rows(p.text(), "griddata"):
            w = r[0].upper()
            if w == "ICELLTYPE":
                on = True
                continue
            if on and w in ("CONSTANT", "INTERNAL", "FACTOR", "IPRN", "LAYERED"):
                vals += [t for t in r[1:] if t.lstrip("-").isdigit()]
                continue
            if on and w in ("OPEN/CLOSE",):
                return True
            if on and w.lstrip("-").isdigit():
                vals += [t for t in r if t.lstrip("-").isdigit()]
                continue
            on = False
    return not vals or any(int(v) != 0 for v in vals)


def check_porosity_sy(sim, gwf):
    gwts = coupled(sim, gwf, "GWT6")
    if not gwts or not gwf.pkgs("STO6"):
        return
    cbcf = None
    for p in gwf.pkgs("OC6"):
        cbcf = fileout(p, "BUDGET")
    name0 = "GWT porosity = STO sy where the water table moves"
    if not convertible(gwf):
        return                                     # every cell confined (ICELLTYPE 0): no water table moves
    if cbcf is None or not cbcf.exists() or cbcf.stat().st_size == 0:
        say("SKIP", name0, f"{gwf.name}: no GWF budget file (OC budget_filerecord + NPF save_saturation)")
        return
    cb = flopy.utils.CellBudgetFile(str(cbcf), precision="double")
    if not any(r.decode().strip() == "DATA-SAT" for r in cb.get_unique_record_names()):
        say("SKIP", name0, f"{gwf.name}: no DATA-SAT in the budget file (NPF save_saturation)")
        return
    sats = cb.get_data(text="DATA-SAT")
    nn = max(int(np.max(s["node"])) for s in sats)
    a = np.zeros((len(sats), nn))
    for k, s in enumerate(sats):
        a[k, np.asarray(s["node"]) - 1] = s["sat"]
    moving = ((a.max(0) - a.min(0)) > 1e-6) & (a.min(0) < 1.0 - 1e-9) & (a.max(0) > 1e-9)
    if not moving.any():
        say("PASS", "GWT porosity = STO sy where the water table moves", "no cell with a moving water table")
        return
    s = loadsim(sim.ws, ["dis", "sto", "mst"])
    sy = np.asarray(s.get_model(gwf.name).get_package("sto").sy.array, float).ravel()
    for t in gwts:
        por = np.asarray(s.get_model(t.name).get_package("mst").porosity.array, float).ravel()
        d = np.abs(por - sy)[moving]
        name = f"{t.name}: MST porosity = STO sy where the water table moves"
        if d.max() > 1e-3:
            # WARN, not FAIL: porosity and sy are both physical inputs and a problem may give them different values
            # (bench HPK08: porosity 0.30, sy 0.25 stated, answer correct); the cost is a GWT mass error of a few %
            say("WARN", name, f"{int(moving.sum())} cells, porosity {por[moving].mean():.3g} vs sy {sy[moving].mean():.3g}: "
                              "the GWT mass and its budget disagree where the water table moves (tested 3.8 %, P6); "
                              "fine only if the problem gives both values")
        else:
            say("PASS", name, f"{int(moving.sum())} cells")


# ------------------------------------------------------------------------------------------------ 5
def flow_sim_of_prt(sim, prt, sims):
    for et, _, m1, m2 in sim.exchanges:
        if et == "GWF6-PRT6" and m2 == prt.name.upper():
            return sim, sim.models[m1]
    for p in prt.pkgs("FMI6"):
        for tok in block_rows(p.text(), "packagedata"):
            if len(tok) >= 3 and tok[0].upper() == "GWFBUDGET":
                f = (sim.ws / tok[2]).resolve()
                for s in sims:
                    if s.ws.resolve() == f.parent:
                        g = [m for m in s.models.values() if m.mtype == "GWF6"]
                        if g:
                            return s, g[0]
    return None, None


def check_prt_stops(sim, sims):
    for prt in [m for m in sim.models.values() if m.mtype == "PRT6"]:
        fs, gwf = flow_sim_of_prt(sim, prt, sims)
        if gwf is None:
            say("WARN", f"{prt.name}: stop zones on wells", "flow simulation not found under WS")
            continue
        fsim = loadsim(fs.ws, ["dis", "wel", "maw"])
        fm = fsim.get_model(gwf.name)
        wells = set()
        for p in fm.packagelist:
            if p.package_type == "wel":
                for kper in range(fsim.tdis.nper.get_data()):
                    spd = p.stress_period_data.get_data(kper)
                    if spd is not None:
                        wells |= {tuple(int(v) for v in r["cellid"]) for r in spd if r["q"] < 0}
            if p.package_type == "maw":
                wells |= {tuple(int(v) for v in r["cellid"]) for r in p.connectiondata.get_data()}
        psim = loadsim(sim.ws, ["dis", "mip", "prp"])
        pm = psim.get_model(prt.name)
        iz = pm.get_package("mip").izone.array
        iz = np.zeros(pm.modelgrid.shape, int) if iz is None else np.asarray(iz, int).reshape(pm.modelgrid.shape)
        stops, weak = set(), False
        for p in pm.packagelist:
            if p.package_type == "prp":
                if p.istopzone.get_data() is not None:
                    stops.add(int(p.istopzone.get_data()))
                weak |= bool(p.stop_at_weak_sink.get_data())
        miss = [c for c in sorted(wells) if not weak and int(iz[c]) not in stops]
        name = f"{prt.name}: every extracting well cell is a stop zone"
        if miss:
            say("FAIL", name, f"{len(miss)} of {len(wells)} well cells {miss[:4]} not in an istopzone zone "
                              "(particles pass through weak sinks, prt P1-P3)")
        else:
            say("PASS", name, f"{len(wells)} well cells, istopzone {sorted(stops)}" + (" + stop_at_weak_sink" if weak else ""))


# ------------------------------------------------------------------------------------------------ 6
def check_grids(sim, gwf):
    trs = coupled(sim, gwf, "GWT6") + coupled(sim, gwf, "GWE6")
    if not trs:
        return
    s = loadsim(sim.ws, ["dis", "disv", "disu"])
    g = s.get_model(gwf.name).modelgrid
    for t in trs:
        tg = s.get_model(t.name).modelgrid
        same = (g.shape == tg.shape and np.allclose(g.top, tg.top) and np.allclose(g.botm, tg.botm)
                and (g.grid_type != "structured" or (np.allclose(g.delr, tg.delr) and np.allclose(g.delc, tg.delc))))
        say("PASS" if same else "FAIL", f"{t.name}: DIS = {gwf.name} DIS",
            "" if same else "MF6 does not check this: the transport grid differs (gwt P7, gwe P8)")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("ws", type=Path)
    ap.add_argument("--only-ws", action="store_true", help="check only the simulation in WS (mfsim.nam in WS), not "
                    "the ones below it (check_all runs it once per simulation); flow simulations of a PRT model are "
                    "still looked up next to WS")
    a = ap.parse_args()
    ws = a.ws.resolve()
    if a.only_ws:
        if not (ws / "mfsim.nam").exists():
            print(f"[FAIL] no mfsim.nam in {a.ws}")
            return 1
        mine = load_sim(ws)
        sims = [mine] + [load_sim(p) for p in find_sims(ws.parent, depth=1) if p.resolve() != ws]
        todo = [mine]
    else:
        sims = [load_sim(p) for p in find_sims(ws)]
        todo = sims
    if not sims:
        print(f"[FAIL] no mfsim.nam under {a.ws}")
        return 1
    for sim in todo:
        print(f"--- {sim.ws}")
        if not sim.normal:
            say("FAIL", "normal termination", "mfsim.lst has no Normal termination: run check_all for the error")
            continue
        for gwf in [m for m in sim.models.values() if m.mtype == "GWF6"]:
            check_counterparts(sim, gwf)
            check_rain_on_lake(sim, gwf)
            check_mvr_inflow(sim, gwf)
            check_porosity_sy(sim, gwf)
            check_grids(sim, gwf)
        check_prt_stops(sim, sims)
    nf = sum(s == "FAIL" for s, _, _ in RES)
    nw = sum(s == "WARN" for s, _, _ in RES)
    print(f"check_recipes: {len(RES)} checks, {nf} FAIL, {nw} WARN -> {'FAIL' if nf else 'PASS'}")
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main())
