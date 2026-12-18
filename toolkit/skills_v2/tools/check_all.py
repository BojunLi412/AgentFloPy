"""Run every applicable skills_v2 check script on a MODFLOW 6 workspace. Exit code 1 if any check FAILs.

Usage:
  python skills_v2/tools/check_all.py WS [--pass KEY:"ARGS"]... [--skip KEY]... [--jobs N] [--dry-run]

WS is a simulation folder (with mfsim.nam) or a folder holding several simulations (e.g. gwf/ and
prt/ coupled through FMI, or several run folders; searched up to 3 levels deep). check_all reads
mfsim.nam (models, exchanges) and every model name file (grid, packages), then runs each check
script of the REGISTRY below that applies, with the model and package names it found and with
the scripts' default options only (no analytical comparison).

  --pass KEY:ARGS   extra arguments for every run of check KEY, only when you mean them, e.g.
                    --pass maw:--allow-reduction      (a head-limited MAW well: shortfall expected)
                    --pass gwf:--allow-dry            (cells are meant to go dry)
                    --pass "gwf:--thiem -500 100 50 100 200"   (an analytical option, see below)
  --skip KEY        do not run check KEY
  --jobs N          run N checks at a time (default 1)
  --dry-run         print the layout and the commands, run nothing

Output: the layout, then each check's own output grouped by check, a summary table, the optional
analytical commands that apply to this model (with placeholders: check_all cannot know Q, T, S,
...), and one final line:
  check_all: N check runs: P PASS, F FAIL, W WARN, I INFO, S SKIP lines; K checks skipped, E errors -> PASS|FAIL
Line tags of the check scripts:
  [FAIL] a likely physics or setup error: fix it or report it. Only FAIL lines decide the verdict.
  [WARN] a plausible problem worth a look (e.g. an accuracy or consistency concern); not a failure.
  [INFO] a fact or a convention note (units, datum, optional sensitivities); not a failure.
  [SKIP] that check could not be made (an output, option or grid it needs is missing; the line says
         what to add); the model is not wrong, but that part is unchecked.
Every simulation also gets tools/audit_defaults.py (check key "audit"): MF6 defaults and settings that commonly
signal a mistake, read from the input files the run wrote. Before answering, run tools/finish_gate.py WS.
Exit code: 0 no FAIL; 1 at least one FAIL; 2 no FAIL but a check script crashed (ERROR: that check
gave no verdict, so the model is NOT checked; read its traceback) or no check applied at all.
A whole check run can also be [SKIP]ped (e.g. a package check that cannot read a DISV grid).
"""

from __future__ import annotations

import argparse
import os
import re
import shlex
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

SKILLS = Path(__file__).resolve().parents[1]          # skills_v2/


# ================================================================================================
# REGISTRY: which check script applies to what, and how to call it.
#
# Each Check says:
#   key      short name, used by --pass KEY:... and --skip KEY (use the skill name without -builder)
#   script   path below skills_v2/
#   model    the model type that triggers it: GWF6, GWT6, GWE6 or PRT6
#   packages the check runs only if the model (for GWT6/GWE6/PRT6: also its GWF) has one of these
#            package types (name-file ftype, e.g. "MAW6"); empty = always for that model type
#   per      "model": one run per triggering model; "package": one run per matching package
#   grids    grid packages (of the flow model) the script can read; other grids are SKIPPED with a
#            note, because the script opens <gwf>.dis.grb or assumes DIS row/column indices
#   runs     function(ctx) -> list of Run(ws, args) or a Skip(reason). ctx has .sim, .model,
#            .pkg (per="package"), .gwf (the flow Model) and helper methods (see Ctx). Pass only
#            the names detected and default options, never an analytical option.
#   hints    optional analytical commands: (condition(ctx) -> bool, "ARGS with PLACEHOLDERS", "when to use")
#
# To add a skill: write skills_v2/<name>-builder/scripts/check_<name>.py (usage docstring, exit
# code 1 on FAIL only, one "[PASS]/[FAIL]/[WARN]/[INFO]/[SKIP] text" line per check), append a Check here, and add its
# template modes and negative controls to tools/test_check_all.py (CASES).
# ================================================================================================


@dataclass
class Check:
    key: str
    script: str
    model: str
    runs: Callable
    packages: tuple = ()
    per: str = "model"
    grids: tuple = ("DIS6", "DISV6", "DISU6")      # GWF grids; CHF/OLF checks name their own
    hints: list = field(default_factory=list)


@dataclass
class Run:
    ws: Path
    args: list


@dataclass
class Skip:
    reason: str


def _gwf_runs(c):
    args = ["--gwf", c.model.name]
    if c.model.pkgs("UZF6"):
        # cells above the water table under UZF are dry by design (thick vadose zone, Newton);
        # check_uzf.py checks that zone, so do not flag them here
        args.append("--allow-dry")
    return [Run(c.sim.ws, args)]


def _transport_runs(flag):
    def f(c):
        if c.gwf is None:
            return Skip(f"{c.model.mtype[:3]} model '{c.model.name}' has no GWF6-{c.model.mtype} exchange in this "
                        f"simulation (flow through FMI?): {Path(c.check.script).name} needs GWF and "
                        f"{c.model.mtype[:3]} in one simulation. Check the transport budget in {c.model.name}.lst by hand.")
        return [Run(c.sim.ws, ["--gwf", c.gwf.name, flag, c.model.name])]
    return f


def _prt_runs(c):
    if c.gwf is not None:                                        # GWF6-PRT6 exchange, one simulation
        return [Run(c.sim.ws, ["--gwf", c.gwf.name, "--prt", c.model.name])]
    flow = c.fmi_flow_sim()                                      # FMI: flow in another simulation
    if flow is None:
        return Skip(f"PRT model '{c.model.name}' has no GWF6-PRT6 exchange, and the flow simulation its FMI reads "
                    "(GWFBUDGET/GWFHEAD) is not under WS: run check_all on the folder that holds both gwf/ and prt/")
    fsim, fgwf = flow
    if c.sim.ws.name != "prt" or fsim.ws.name != "gwf" or fsim.ws.parent != c.sim.ws.parent:
        return Skip(f"FMI layout {fsim.ws} + {c.sim.ws}: check_prt.py only reads the layout WS/gwf + WS/prt; "
                    "rename the two folders to gwf/ and prt/ under one parent, or check the PRT run by hand")
    return [Run(c.sim.ws.parent, ["--gwf", fgwf.name, "--prt", c.model.name])]


def _sfr_runs(c):
    base = ["--gwf", c.model.name, "--sfr", c.pkg.pname]
    gwts = c.coupled("GWT6")
    if not gwts:
        return [Run(c.sim.ws, base)]
    out = []
    for t in gwts:
        sft = c.transport_pkg(t, "SFT6", c.pkg.pname)
        out.append(Run(c.sim.ws, base + ["--gwt", t.name] + (["--sft", sft.pname] if sft else [])))
    return out


def _lak_runs(c):
    laks = c.model.pkgs("LAK6")
    if len(laks) > 1:
        c.note(f"check_lak.py checks only the first LAK package ({laks[0].pname}); "
               f"{', '.join(p.pname for p in laks[1:])} not checked")
    gwt = [t for t in c.coupled("GWT6") if t.pkgs("LKT6")]
    for t in c.coupled("GWT6"):
        if not t.pkgs("LKT6"):
            c.note(f"GWT model {t.name} has no LKT: lake water that leaks to the aquifer enters it at C = 0 "
                   "unless SSM lists the LAK package (lak-builder SKILL.md)")
    return [Run(c.sim.ws, ["--gwf", c.model.name] + (["--gwt", gwt[0].name] if gwt else []))]


def _uzf_runs(c):
    """check_uzf.py with --gwt of every coupled GWT model (it FAILs a GWT without a UZT for this UZF when UZF
    recharge reaches the water table: that water would enter at C = 0)."""
    gwts = c.coupled("GWT6")
    if not gwts:
        return [Run(c.sim.ws, ["--gwf", c.model.name])]
    return [Run(c.sim.ws, ["--gwf", c.model.name, "--gwt", t.name]) for t in gwts]


def _buy_runs(c):
    species = []
    for p in c.model.pkgs("BUY6") + c.model.pkgs("VSC6"):
        for tok in block_rows(p.text(), "packagedata"):
            if len(tok) >= 4 and tok[3].upper() not in species:
                species.append(tok[3].upper())
    out = []
    for s in species:
        m = c.sim.models.get(s)
        flag = "--gwe" if m is not None and m.mtype == "GWE6" else "--gwt"
        out.append(Run(c.sim.ws, ["--gwf", c.model.name, flag, m.name if m else s]))
    return out or [Run(c.sim.ws, ["--gwf", c.model.name])]


def _mvr_runs(c):
    """check_mvr.py on the GWF model, with --gwt / --gwe of a coupled transport model that has MVT / MVE."""
    args = ["--gwf", c.model.name]
    for mtype, ftype, flag in (("GWT6", "MVT6", "--gwt"), ("GWE6", "MVE6", "--gwe")):
        ms = [t for t in c.coupled(mtype) if t.pkgs(ftype)]
        if ms:
            args += [flag, ms[0].name]
        if len(ms) > 1:
            c.note(f"check_mvr.py checks one {ftype[:-1]} model ({ms[0].name}); "
                   f"{', '.join(m.name for m in ms[1:])} not checked")
    return [Run(c.sim.ws, args)]


def _has_delay_beds(c):
    """True if the CSUB package lists a DELAY interbed in its packagedata."""
    rows = block_rows(c.pkg.text(), "packagedata") if c.pkg else []
    return any(t.upper() == "DELAY" for r in rows for t in r)


def _has(*ftypes):
    """True if the model, its flow model or a transport model coupled to that flow model has a package."""
    def f(c):
        models = [c.model] + ([c.flow] if c.flow is not None else [])
        if c.gwf is not None:
            models += [m for t in ("GWT6", "GWE6") for m in Ctx(c.check, c.sim, c.gwf, c.sims).coupled(t)]
        return any(m.pkgs(ft) for m in models for ft in ftypes)
    return f


def _transient(c):
    return (c.flow or c.model).transient()


def _one_row(c):
    return (c.flow or c.model).dim("NROW") == 1


def _single_layer_maw(c):
    rows = block_rows(c.pkg.text(), "packagedata") if c.pkg else []
    return bool(rows) and all(len(r) > 5 and r[5] == "1" for r in rows)


def _steady(c):
    return not _transient(c)


# ---------------------------------------------------------------- iterate / exchange / timeseries / reactive / props
def _iterate_runs(c):
    """check_iterate.py on a workspace holding iterate_log.json (tools_iterate.IterLog); --no-check-all: check_all
    runs on the final model already (no recursion)."""
    return [Run(c.sim.ws, ["--no-check-all"])] if (c.sim.ws / "iterate_log.json").exists() else []


_SAME_FAMILY = ("GWF6-GWF6", "GWT6-GWT6", "GWE6-GWE6")


def _exchange_runs(c):
    """check_exchange.py once per simulation that joins models of one type (GWF-GWF, GWT-GWT, GWE-GWE)."""
    if not any(et in _SAME_FAMILY for et, *_ in c.sim.exchanges):
        return []
    if c.model.grid not in ("DIS6", "DISV6"):
        return Skip(f"check_exchange.py reads DIS and DISV grids only; model '{c.model.name}' is {c.model.grid}: "
                    "the exchange is not checked automatically")
    return [Run(c.sim.ws, [])]


def _options(p) -> list:
    return block_rows(p.text(), "options") if p else []


def _filein(p, ftype) -> list:
    """Files named '<ftype> FILEIN f' in the OPTIONS block of package p."""
    return [r[2] for r in _options(p) if len(r) >= 3 and r[0].upper() == ftype and r[1].upper() == "FILEIN"]


def _tdis_file(sim) -> Path | None:
    for r in block_rows(read(sim.ws / "mfsim.nam"), "timing"):
        if len(r) >= 2 and r[0].upper() == "TDIS6":
            return sim.ws / r[1]
    return None


def _ts_features(c) -> set:
    """Time-series input of the flow model and its coupled transport models: 'TS' / 'TAS' (TS6 / TAS6 FILEIN in
    a package's OPTIONS), 'SPC' (SPC6 / SPCA6 files in the SSM / ESM FILEINPUT block), 'ATS' (ATS6 in TDIS)."""
    out = set()
    gwf = c.gwf or c.model
    models = [gwf] + [m for t in ("GWT6", "GWE6") for m in Ctx(c.check, c.sim, gwf, c.sims).coupled(t)]
    for m in models:
        for p in m.packages:
            for ft in ("TS6", "TAS6"):
                if _filein(p, ft):
                    out.add(ft[:-1])
            if p.ftype in ("SSM6", "ESM6"):
                if any(len(r) >= 2 and r[1].upper() in ("SPC6", "SPCA6") for r in block_rows(p.text(), "fileinput")):
                    out.add("SPC")
    tdis = _tdis_file(c.sim)
    if tdis is not None and any(len(r) >= 3 and r[0].upper() == "ATS6" for r in block_rows(read(tdis), "options")):
        out.add("ATS")
    return out


def _has_ts(*feat):
    def f(c):
        return bool(_ts_features(c) & set(feat))
    return f


def _ts_runs(c):
    """check_timeseries.py on a GWF model whose simulation uses TS / TAS / SPC / ATS input, with --gwt of the
    first coupled GWT model."""
    if not _ts_features(c):
        return []
    gwts = c.coupled("GWT6")
    if len(gwts) > 1:
        c.note(f"check_timeseries.py checks one GWT model ({gwts[0].name}); "
               f"{', '.join(m.name for m in gwts[1:])} not checked")
    return [Run(c.sim.ws, ["--gwf", c.model.name] + (["--gwt", gwts[0].name] if gwts else []))]


_MST_DECAY = ("FIRST_ORDER_DECAY", "ZERO_ORDER_DECAY")
_MST_ARRAYS = ("DISTCOEF", "SP2", "DECAY", "DECAY_SORBED")


def _mst_settings(c) -> dict:
    """MST options and griddata arrays of a GWT model: {"sorption": TYPE|None, "decay": [keywords],
    "arrays": [names]} (an array without its keyword is ignored by MF6: reactive-builder P8)."""
    mst = (c.model.pkgs("MST6") or [None])[0]
    if mst is None:
        return {"sorption": None, "decay": [], "arrays": []}
    opts = _options(mst)
    sorp = next((r[1].upper() if len(r) > 1 else "LINEAR" for r in opts if r[0].upper() == "SORPTION"), None)
    decay = [r[0].upper() for r in opts if r[0].upper() in _MST_DECAY]
    arrays = [r[0].upper() for r in block_rows(mst.text(), "griddata") if r[0].upper() in _MST_ARRAYS]
    return {"sorption": sorp, "decay": decay, "arrays": arrays}


def _reactive(c) -> bool:
    """MST sets sorption or decay (options), or holds sorption / decay arrays (griddata)."""
    m = _mst_settings(c)
    return bool(m["sorption"] or m["decay"] or m["arrays"])


def _freundlich(c) -> bool:
    return _mst_settings(c)["sorption"] == "FREUNDLICH"


def _sorbs(c) -> bool:
    return bool(_mst_settings(c)["sorption"])


def _decays(c) -> bool:
    m = _mst_settings(c)
    return bool(m["decay"]) or any(a.startswith("DECAY") for a in m["arrays"])


def _chain(c) -> bool:
    """A decay-chain daughter: this GWT model has SRC and another GWT model of the same flow model decays."""
    if not c.model.pkgs("SRC6") or c.gwf is None:
        return False
    others = [t for t in Ctx(c.check, c.sim, c.gwf, c.sims).coupled("GWT6") if t is not c.model]
    return any(_decays(Ctx(c.check, c.sim, t, c.sims)) for t in others)


def _no_flow(c) -> bool:
    """No CHD / WEL / GHB / RIV / DRN / RCH / EVT in the flow model (closed cells: batch reactors)."""
    f = c.gwf
    return f is not None and not any(f.pkgs(t) for t in ("CHD6", "WEL6", "GHB6", "RIV6", "DRN6", "RCH6", "EVT6"))


def _reactive_runs(c):
    if not _reactive(c):
        return []
    if c.model.pkgs("IST6"):
        return Skip(f"GWT model '{c.model.name}' has IST: check_reactive.py counts the mobile domain only (its mass "
                    "balance would miss the immobile mass); check_ist.py checks this model")
    if c.gwf is None:
        return Skip(f"GWT model '{c.model.name}' has no GWF6-GWT6 exchange in this simulation: check_reactive.py "
                    "needs GWF and GWT in one simulation")
    return [Run(c.sim.ws, ["--gwt", c.model.name, "--gwf", c.gwf.name])]


def _api_runs(c):
    """check_api.py on a simulation run through the MF6 API (libmf6 / modflowapi): detected by the
    api_log.json that api-builder/tools_api.ApiLog writes (an API run cannot be seen in the input files)."""
    return [Run(c.sim.ws, [])] if (c.sim.ws / "api_log.json").exists() else []


def _chf_runs(c):
    """check_chf.py on a CHF (channel flow) model. EXPERIMENTAL: the release MF6 refuses CHF; results need the
    develop/nightly build ($MF6_DEVELOP, scripts/get_mf6_develop.sh)."""
    return [Run(c.sim.ws, ["--chf", c.model.name])]


def _olf_runs(c):
    """check_olf.py on an OLF (overland flow) model, with its OLF6-GWF6 partner if any. EXPERIMENTAL (as CHF)."""
    me = c.model.name.upper()
    gwfs = [m2 for et, _, m1, m2 in c.sim.exchanges if et == "OLF6-GWF6" and m1 == me and m2 in c.sim.models]
    return [Run(c.sim.ws, ["--olf", c.model.name] + (["--gwf", c.sim.models[gwfs[0]].name] if gwfs else []))]


def _recipes_runs(c):
    """check_recipes.py --only-ws on a simulation that combines packages / models: a GWF model with a coupled
    GWT/GWE model (transport counterparts, porosity vs sy, grids), LAK with RCH/EVT (rain on the lake), MVR
    (receivers with INFLOW), or a PRT model in the same simulation (stop zones)."""
    m = c.model
    combo = (c.coupled("GWT6") or c.coupled("GWE6") or m.pkgs("MVR6")
             or (m.pkgs("LAK6") and (m.pkgs("RCH6") or m.pkgs("EVT6")))
             or any(mm.mtype == "PRT6" for mm in c.sim.models.values()))
    return [Run(c.sim.ws, ["--only-ws"])] if combo else []


_GRID_FTYPES = ("CHD6", "WEL6", "RIV6", "GHB6", "DRN6")


def _props_features(c) -> set:
    """Time-varying properties (TVK / TVS), array input (RCH / EVT READASARRAYS), grid input (READARRAYGRID) and
    OBS of a GWF model."""
    out = set()
    for p in c.model.packages:
        opts = {r[0].upper() for r in _options(p)}
        if p.ftype == "NPF6" and _filein(p, "TVK6"):
            out.add("TVK")
        if p.ftype == "STO6" and _filein(p, "TVS6"):
            out.add("TVS")
        if p.ftype in ("RCH6", "EVT6") and "READASARRAYS" in opts:
            out.add("ARRAYS")
        if p.ftype in _GRID_FTYPES and "READARRAYGRID" in opts:
            out.add("GRID")
        if p.ftype == "OBS6" or _filein(p, "OBS6"):
            out.add("OBS")
    return out


def _has_props(*feat):
    def f(c):
        return bool(_props_features(c) & set(feat))
    return f


def _props_runs(c):
    f = _props_features(c)
    if not f:
        return []
    if c.model.grid != "DIS6":
        return Skip(f"check_props.py reads DIS grids only; model '{c.model.name}' ({c.model.grid}) has "
                    f"{', '.join(sorted(f))}: not checked automatically")
    return [Run(c.sim.ws, ["--gwf", c.model.name])]


def _always(c):
    return True


def _audit_runs(c):
    """tools/audit_defaults.py once per simulation (--sim-only): MF6 defaults and settings that commonly signal a
    mistake (ATH2, ICONVERT, S vs SS, SSM coverage, PRT IFLOWFACE, LAK/SFR unit conversions, MST keywords, ...)."""
    return [Run(c.sim.ws, ["--sim-only"])]


REGISTRY: list[Check] = [
    Check("gwf", "gwf-builder/scripts/check_gwf.py", "GWF6", _gwf_runs, grids=("DIS6",), hints=[
        (_always, "--expect steady|transient", "state the intended regime"),
        (_always, "--time-units UNIT", "the time unit K, Q and RCH were converted to (TDIS is only a label)"),
        (_always, "--hmin H --hmax H", "physical head bounds"),
        (_one_row, "--profile linear --hl HL --hr HR [--rch R --k K --b B]", "1D confined strip between two CHD columns"),
        (_one_row, "--profile dupuit --hl HL --hr HR [--rch R --k K] [--base Z]", "1D unconfined strip"),
        (lambda c: _one_row(c) and _has("GHB6")(c), "--ghb BHEAD COND HR K B", "1D strip with a GHB at the left end"),
        (lambda c: _has("WEL6")(c) and _steady(c), "--thiem Q T R1 R2 [R3 ...]", "steady pumping well, confined"),
        (lambda c: _has("WEL6")(c) and _transient(c), "--theis Q T S H0 R1 [R2 ...] --tmin T",
         "transient pumping well, confined, infinite-acting"),
    ]),
    Check("disv", "disv-builder/scripts/check_disv.py", "GWF6", _gwf_runs, grids=("DISV6",), hints=[
        (_always, "--ref REFWS [--ref-gwf gwf] [--ref-tol M] [--exclude-r R]", "compare heads with a DIS/DISV twin"),
        (_has("WEL6"), "--thiem Q T R1 R2 [R3 ...]", "steady pumping well, confined"),
        (_always, "--xt3d on|off", "state the intended XT3D setting"),
    ]),
    Check("gwt", "gwt-builder/scripts/check_gwt.py", "GWT6", _transport_runs("--gwt"), hints=[
        (_always, "--cmin CMIN --cmax CMAX", "concentration bounds (e.g. 0 and the source C)"),
        (_one_row, "--ogata X V ALPHA_L C0 [DIFFC] --inlet flux|dirichlet --x0 X0",
         "1D column breakthrough (flux: CHD/WEL+SSM inflow; dirichlet: CNC, x0 = DELR/2)"),
    ]),
    Check("gwe", "gwe-builder/scripts/check_gwe.py", "GWE6", _transport_runs("--gwe"), grids=("DIS6",), hints=[
        (_always, "--tmin TMIN --tmax TMAX", "temperature bounds"),
        (_has("CTP6"), "--erfc X T0 T1 --x0 X0", "no-flow conduction from a CTP step"),
        (_one_row, "--ogata X T0 T1 --inlet dirichlet|flux --x0 X0", "1D advection-conduction from a CTP or CHD+SSM source"),
        (_one_row, "--block X1 X2 T0 T1", "initial warm/cold zone advected downstream"),
        (_has("SSM6"), "--mix X [--aux TEMPERATURE]", "T downstream = inflow-weighted mean of aux temperatures"),
        (_has("ESL6"), "--esl RATE_J_PER_D T0", "closed no-flow box with an ESL source"),
    ]),
    Check("prt", "prt-builder/scripts/check_prt.py", "PRT6", _prt_runs, grids=("DIS6",), hints=[
        (_always, "--travel V [V_LAYER2 ...] --porosity N", "uniform flow: travel time = distance / v"),
        (_has("WEL6"), "--well XW YW", "no particle passes through a (weak-sink) well cell"),
        (_has("WEL6"), "--well XW YW --capture Q B QDARCY", "capture zone of a well in uniform flow"),
        (_always, "--allow-timeout", "only if particles are meant to stop at the end of the simulation"),
    ]),
    Check("maw", "maw-builder/scripts/check_maw.py", "GWF6", lambda c: [Run(c.sim.ws, [
        "--gwf", c.model.name, "--maw", c.pkg.pname])], packages=("MAW6",), per="package", hints=[
        (lambda c: _steady(c) and _single_layer_maw(c), "--thiem T R1 [--skin HK_SKIN R_SKIN K]",
         "single-layer confined steady well: well-bore head"),
        (lambda c: _transient(c) and _single_layer_maw(c), "--theis T S H0 --tmin T",
         "single-layer confined transient well: well-bore drawdown"),
        (_always, "--allow-reduction", "only if rate reduction (head_limit, rate_scaling, shut_off) is intended"),
    ]),
    Check("sfr", "sfr-builder/scripts/check_sfr.py", "GWF6", _sfr_runs, packages=("SFR6",), per="package",
          grids=("DIS6",), hints=[
        (_always, "--manning", "rectangular wide channels: depth vs Manning"),
        (_has("SFT6"), "--mixing", "steady SFT mixing along the network"),
        (lambda c: _has("WEL6")(c) and _transient(c), "--depletion Q DIST T S [LAMBDA] --tmin T",
         "stream depletion by a pumping well vs Glover/Hunt"),
        (_always, "--allow-dry", "only if reaches are meant to go dry"),
    ]),
    Check("lak", "lak-builder/scripts/check_lak.py", "GWF6", _lak_runs, packages=("LAK6",), hints=[
        (_always, "--expect steady|transient", "lake storage term zero / nonzero"),
        (_always, "--smin S --smax S", "stage bounds"),
        (_has("LKT6"), "--cmin C --cmax C", "lake concentration bounds"),
        (_always, "--allow-dry-lake", "only if the lake is meant to dry out"),
    ]),
    Check("uzf", "uzf-builder/scripts/check_uzf.py", "GWF6", _uzf_runs, packages=("UZF6",), grids=("DIS6",), hints=[
        (_always, "--kw FINF VKS THTR THTS EPS DEPTH [--thti THTI]", "1D column: wetting-front arrival vs kinematic wave"),
        (_always, "--et PET", "ET demand fully met (water table inside the extinction depth)"),
        (_has("DRN6"), "--expect-seep", "groundwater seepage expected"),
        (_has("UZT6"), "--kw ... --cinf C", "UZT solute arrival with the wetting front"),
    ]),
    Check("buy", "buy-builder/scripts/check_buy.py", "GWF6", _buy_runs, packages=("BUY6", "VSC6"),
          grids=("DIS6",), hints=[
        (_always, "--cmin CMIN --cmax CMAX", "concentration/temperature bounds (e.g. 0 and 35)"),
        (_always, "--henry X_REF --cmax CSEA", "Henry problem toe position"),
        (_always, "--wedge Q K B X_COAST --cmax CSEA", "steady saltwater wedge vs Glover/Pool-Carrera"),
        (_always, "--sherwood SH_REF", "closed-box free convection"),
        (_has("VSC6"), "--vsc", "1D row with VSC: CHD flow vs series resistance"),
    ]),
    Check("gwe_adv", "gwe-adv-builder/scripts/check_gwe_adv.py", "GWE6", _transport_runs("--gwe"),
          grids=("DIS6",), hints=[
        (_has("SFE6"), "--mixing", "steady SFE reach mixing incl. streambed conduction"),
        (_has("LKE6"), "--tank T_IN", "closed constant-volume lake vs exponential approach to T_IN"),
        (_has("MWE6"), "--pumped", "MWE pumped temperature vs flow-weighted layer temperatures"),
        (_has("UZE6"), "--front T0 T1 [--gwt GWT]", "UZE heat-front speed in a column"),
        (_always, "--tmin TMIN --tmax TMAX", "temperature bounds of every feature and cell"),
    ]),
    Check("mvr", "mvr-builder/scripts/check_mvr.py", "GWF6", _mvr_runs, packages=("MVR6",), hints=[
        (_always, "--rtol R", "mover balance tolerance, relative to the largest mover rate (default 1e-6)"),
    ]),
    Check("disu", "disu-builder/scripts/check_disu.py", "GWF6", _gwf_runs, grids=("DISU6",), hints=[
        (_always, "--ref REFWS [--ref-gwf gwf] [--ref-tol M] [--exclude-r R]", "compare heads with a DIS/DISV/DISU twin"),
        (_has("WEL6"), "--thiem Q T R1 R2 [R3 ...]", "steady pumping well, confined (r1 >= 4 cells)"),
        (_always, "--gnc on|off --xt3d on|off", "state the intended GNC / XT3D setting"),
    ]),
    Check("hfb", "hfb-builder/scripts/check_hfb.py", "GWF6", lambda c: [Run(c.sim.ws, ["--gwf", c.model.name])],
          packages=("HFB6",), grids=("DIS6", "DISV6"), hints=[
        (_always, "--series HL HR L K HYDCHR", "1D flow through a full-width wall"),
        (_always, "--ref REFWS [--ref-gwf gwf] [--ref-tol P]", "twin with the wall as fine low-K cells"),
    ]),
    Check("ist", "ist-builder/scripts/check_ist.py", "GWT6", _transport_runs("--gwt"), packages=("IST6", "SRC6"),
          grids=("DIS6",), hints=[
        (_has("IST6"), "--thm THM --thim THIM --zeta ZETA [--rhob RHOB] [--decay-im LAM [LAMS]] [--cim0 C]",
         "intended bulk porosities, transfer rate, density, decay, initial immobile C"),
        (lambda c: _has("IST6")(c) and _one_row(c), "--mim X C0 [--pulse T0] [--x0 X0]",
         "1D column vs the mobile-immobile Laplace solution (+ moments with --pulse)"),
        (_has("SRC6"), "--mdot MDOT [--src PNAME]", "intended total SRC rate (mass/time)"),
        (_has("SRC6"), "--point X Y [X Y ...]", "SRC point source in 2D uniform flow vs Wilson & Miller"),
        (_always, "--cmin CMIN --cmax CMAX", "concentration bounds"),
    ]),
    Check("csub", "csub-builder/scripts/check_csub.py", "GWF6", lambda c: [Run(c.sim.ws, [
        "--gwf", c.model.name, "--csub", c.pkg.pname])], packages=("CSUB6",), per="package", grids=("DIS6",), hints=[
        (_always, "--stress-path", "coarse and no-delay compaction recomputed from the heads (confined cells)"),
        (_has_delay_beds, "--terzaghi KV SSV B RNB DH [--icsub N]", "delay bed after a head step (B = one bed)"),
        (_always, "--max-strain S", "strain limit (default 0.05)"),
    ]),
    Check("iterate", "iterate-builder/scripts/check_iterate.py", "GWF6", _iterate_runs, hints=[
        (_always, "--gtol G --cond-max C --truth P1 [P2 ...]",
         "constraint tolerance; identifiability limit; true parameters (synthetic test only)"),
    ]),
    Check("exchange", "exchange-builder/scripts/check_exchange.py", "GWF6", _exchange_runs, hints=[
        (_always, "--ref REFWS [--ref-tol V] [--exclude-r R]", "compare with a single-model (or fine) twin"),
        (_has("WEL6"), "--thiem Q T R1 R2 [R3 ...]", "steady pumping well, confined, read across all models"),
        (_always, "--gnc on|off --xt3d on|off", "state the intended GNC / XT3D setting of the exchange"),
    ]),
    Check("timeseries", "timeseries-builder/scripts/check_timeseries.py", "GWF6", _ts_runs, hints=[
        (_has_ts("ATS"), "--ref REFWS --report-times T [T ...]", "ATS vs a fixed-step run; times you report"),
        (_has_ts("TS", "TAS", "SPC"), "--tol P", "volume / mass integral tolerance in % (default 0.01)"),
    ]),
    Check("reactive", "reactive-builder/scripts/check_reactive.py", "GWT6", _reactive_runs, packages=("MST6",),
          grids=("DIS6",), hints=[
        (_sorbs, "--sorption TYPE --rhob RHOB --kd KD [--sp2 SP2]", "intended MST sorption input (Kd m3/kg, rho_b kg/m3)"),
        (_decays, "--lam LAM [LAMS] | --halflife T [TS] | --zero G [GS]", "intended decay rates"),
        (lambda c: _one_row(c) and not _freundlich(c), "--column X C0 [--steady C0]",
         "1D column vs the Laplace solution (linear sorption, first-order decay)"),
        (lambda c: _one_row(c) and _freundlich(c), "--front C0", "Freundlich front vs the traveling wave"),
        (_no_flow, "--batch", "closed cells vs the batch ODE"),
        (_chain, "--yield Y --chain PARENT", "decay-chain daughter vs Bateman"),
    ]),
    Check("recipes", "recipes-builder/scripts/check_recipes.py", "GWF6", _recipes_runs),
    Check("props", "props-builder/scripts/check_props.py", "GWF6", _props_runs, hints=[
        (_has_props("GRID"), "--allow-dense", "only if grid packages are meant to cover >= 50 % of the cells"),
        (_has_props("TVS"), "--allow-integration", "only if the TVS storage-change integration is intended"),
        (_always, "--rtol R", "relative tolerance of the flow / OBS comparisons (default 1e-6)"),
    ]),
    Check("api", "api-builder/scripts/check_api.py", "GWF6", _api_runs, hints=[
        (_always, "--exe MF6 --replay-tol M", "mf6 for the replay (default <repo>/.bin/mf6); replay tolerance in m"),
        (_always, "--max-disc P --htol H", "budget tolerance (% of the largest TOTAL IN); rule tolerance on the control head"),
    ]),
    Check("chf", "chf-builder/scripts/check_chf.py", "CHF6", _chf_runs, grids=("DISV1D6",), hints=[
        (_always, "--manning wide|rect --outlet-depth D", "steady channel: depth vs Manning normal depth; outlet vs D"),
        (_always, "--wave X C D", "flood wave at X vs Hayami (celerity C, diffusivity D)"),
        (_always, "--junction", "network: outlets = inflow, every junction cell balances"),
        (_always, "--exchange --exchange-ref Q", "CHF6-GWF6: exchange rows vs C(stage - h); total vs an SFR/RIV twin Q"),
        (_always, "--input-only", "ONLY with a release MF6 (refuses CHF, P10): static checks, nothing simulated"),
    ]),
    # model "ANY": runs once per simulation, whatever models it holds (the dedupe key is the simulation folder)
    Check("audit", "tools/audit_defaults.py", "ANY", _audit_runs,
          grids=("DIS6", "DISV6", "DISU6", "DISV1D6", "DIS2D6", "DISV2D6", "?")),
    Check("olf", "olf-builder/scripts/check_olf.py", "OLF6", _olf_runs, grids=("DIS2D6", "DISV2D6"), hints=[
        (_always, "--plane RAIN S0 N", "1-row plane: outflow = rain*area, depth vs kinematic wave at the downstream face"),
        (_always, "--rising RAIN S0 N", "plane from dry: t(50 % of equilibrium outflow) vs kinematic wave"),
        (_always, "--depression ZSPILL", "final ponded volume = volume below the spill"),
        (_always, "--parse-only", "ONLY with a release MF6 (refuses OLF, P13): static checks, nothing simulated"),
    ]),
]


# ================================================================================================
# MF6 input parsing (name files only; the check scripts read everything else)
# ================================================================================================

def strip_comment(line: str) -> str:
    return re.split(r"[#!]", line, 1)[0].strip()


def block_rows(text: str, name: str) -> list[list[str]]:
    """Rows (tokens) of every 'BEGIN name ... END name' block (name is a regex, case-insensitive)."""
    rows = []
    for m in re.finditer(rf"^\s*BEGIN\s+{name}\b[^\n]*\n(.*?)^\s*END\s+{name}\b", text, re.S | re.I | re.M):
        for line in m.group(1).splitlines():
            s = strip_comment(line)
            if s:
                rows.append(shlex.split(s, posix=False) if "'" in s or '"' in s else s.split())
    return [[t.strip("'\"") for t in r] for r in rows]


def read(p: Path) -> str:
    try:
        return p.read_text(errors="replace")
    except OSError:
        return ""


# grid packages of every model type (CHF: DISV1D; OLF: DIS2D / DISV2D)
MODEL_GRIDS = ("DIS6", "DISV6", "DISU6", "DISV1D6", "DIS2D6", "DISV2D6")


@dataclass
class Pkg:
    ftype: str          # e.g. "MAW6"
    fname: Path
    pname: str

    def text(self) -> str:
        return read(self.fname)


@dataclass
class Model:
    mtype: str          # GWF6, GWT6, GWE6, PRT6
    name: str
    nam: Path
    packages: list

    def pkgs(self, ftype: str) -> list:
        return [p for p in self.packages if p.ftype == ftype.upper()]

    @property
    def grid(self) -> str:
        return next((p.ftype for p in self.packages if p.ftype in MODEL_GRIDS), "?")

    def dim(self, key: str) -> int | None:
        for p in self.packages:
            if p.ftype in MODEL_GRIDS:
                for r in block_rows(p.text(), "dimensions"):
                    if r[0].upper() == key.upper() and len(r) > 1:
                        return int(r[1])
        return None

    def transient(self) -> bool:
        """STO present and some period transient. MF6 runs a period TRANSIENT unless STEADY-STATE says otherwise
        (no PERIOD block, or a first block after period 1, leaves period 1 transient: audit_evidence/exp_sto)."""
        for p in self.pkgs("STO6"):
            blocks = sorted((int(m.group(1)), m.group(2).upper()) for m in re.finditer(
                r"^\s*BEGIN\s+PERIOD\s+(\d+)[^\n]*\n(.*?)^\s*END\s+PERIOD", p.text(), re.I | re.M | re.S))
            if not blocks or blocks[0][0] != 1 or any("TRANSIENT" in b for _, b in blocks):
                return True
        return False


@dataclass
class Sim:
    ws: Path
    models: dict        # NAME (upper) -> Model
    exchanges: list     # (etype, file, model1, model2)
    ran: bool
    normal: bool


def load_sim(ws: Path) -> Sim:
    nam = read(ws / "mfsim.nam")
    models = {}
    for tok in block_rows(nam, "models"):
        if len(tok) < 2:
            continue
        mtype, mfile = tok[0].upper(), tok[1]
        mname = tok[2] if len(tok) > 2 else Path(mfile).stem
        mtext = read(ws / mfile)
        pk, count = [], {}
        for r in block_rows(mtext, "packages"):
            ft = r[0].upper()
            count[ft] = count.get(ft, 0) + 1
            pname = r[2] if len(r) > 2 else f"{ft[:-1] if ft.endswith('6') else ft}-{count[ft]}"
            pk.append(Pkg(ft, ws / r[1], pname.upper()))
        models[mname.upper()] = Model(mtype, mname, ws / mfile, pk)
    exch = [(t[0].upper(), t[1], t[2].upper(), t[3].upper()) for t in block_rows(nam, "exchanges") if len(t) >= 4]
    lst = read(ws / "mfsim.lst")
    return Sim(ws, models, exch, bool(lst), "Normal termination" in lst)


def find_sims(root: Path, depth: int = 3) -> list[Path]:
    out = []

    def walk(d: Path, level: int):
        if (d / "mfsim.nam").is_file():
            out.append(d)
        if level >= depth:
            return
        try:
            subs = sorted(p for p in d.iterdir() if p.is_dir() and not p.name.startswith((".", "__")))
        except OSError:
            return
        for s in subs:
            walk(s, level + 1)

    walk(root, 0)
    return out


@dataclass
class Ctx:
    check: Check
    sim: Sim
    model: Model
    sims: list
    pkg: Pkg | None = None
    notes: list = field(default_factory=list)

    @property
    def gwf(self) -> Model | None:
        """The flow model: the model itself for GWF6, else the GWF of its GWF6-<type> exchange."""
        if self.model.mtype == "GWF6":
            return self.model
        for et, _, m1, m2 in self.sim.exchanges:
            if et == f"GWF6-{self.model.mtype}" and m2 == self.model.name.upper() and m1 in self.sim.models:
                return self.sim.models[m1]
        return None

    @property
    def flow(self) -> Model | None:
        """The flow model, also when it sits in another simulation (FMI)."""
        if self.gwf is not None:
            return self.gwf
        f = self.fmi_flow_sim()
        return f[1] if f else None

    def coupled(self, mtype: str) -> list:
        """Models of type mtype coupled to this GWF model by an exchange."""
        me = self.model.name.upper()
        return [self.sim.models[m2] for et, _, m1, m2 in self.sim.exchanges
                if et == f"GWF6-{mtype}" and m1 == me and m2 in self.sim.models]

    def transport_pkg(self, tmodel: Model, ftype: str, flow_pname: str) -> Pkg | None:
        """The advanced transport package (SFT/LKT/MWT/UZT) of tmodel tied to the flow package flow_pname."""
        cand = tmodel.pkgs(ftype)
        for p in cand:
            m = re.search(r"^\s*FLOW_PACKAGE_NAME\s+(\S+)", p.text(), re.I | re.M)
            if m and m.group(1).strip("'\"").upper() == flow_pname.upper():
                return p
        return cand[0] if len(cand) == 1 else None

    def fmi_flow_sim(self):
        """(Sim, GWF Model) that an FMI package of this model reads its GWFBUDGET/GWFHEAD from."""
        for p in self.model.pkgs("FMI6"):
            for tok in block_rows(p.text(), "packagedata"):
                if len(tok) >= 3 and tok[0].upper() in ("GWFBUDGET", "GWFHEAD"):
                    f = (self.sim.ws / tok[2]).resolve()
                    for s in self.sims:
                        if s.ws.resolve() == f.parent:
                            gwfs = [m for m in s.models.values() if m.mtype == "GWF6"]
                            hit = [m for m in gwfs if f.stem.upper() == m.name.upper()]
                            if hit or gwfs:
                                return s, (hit or gwfs)[0]
        return None

    def note(self, text: str) -> None:
        self.notes.append(text)


# ================================================================================================
# planning and running
# ================================================================================================

@dataclass
class Job:
    check: Check
    ws: Path
    args: list
    extra: list
    where: str
    notes: list
    rc: int | None = None
    out: str = ""
    err: str = ""
    skip: str = ""

    @property
    def cmd(self) -> list:
        return [sys.executable, str(SKILLS / self.check.script), str(self.ws), *self.args, *self.extra]

    def count(self, tag: str) -> int:
        return sum(1 for l in self.out.splitlines() if l.startswith(f"[{tag}]"))

    def tally(self) -> str:
        """'P PASS, F FAIL, W WARN' + INFO / SKIP counts when there are any."""
        t = f"{self.count('PASS')} PASS, {self.count('FAIL')} FAIL, {self.count('WARN')} WARN"
        for tag in ("INFO", "SKIP"):
            if self.count(tag):
                t += f", {self.count(tag)} {tag}"
        return t

    @property
    def status(self) -> str:
        """FAIL lines decide; WARN / INFO / SKIP lines never do. A non-zero exit code without a FAIL line is an
        ERROR (traceback, argparse error, timeout: the script gave no verdict)."""
        if self.skip:
            return "SKIP"
        if self.rc is None:
            return "PLANNED"
        nf = self.count("FAIL")
        if nf:
            return "FAIL"
        if self.rc == 0:
            return "PASS"
        return "ERROR"         # crashed (traceback, argparse error, timeout) without a FAIL verdict


def rel(p: Path, root: Path) -> str:
    try:
        r = p.resolve().relative_to(root.resolve())
        return str(r) if str(r) != "." else "."
    except ValueError:
        return str(p)


def plan(root: Path, sims: list, passes: dict, skip: set) -> tuple[list, list]:
    jobs, hints = [], []
    seen = set()
    for sim in sims:
        if not sim.ran:
            continue
        for chk in REGISTRY:
            if chk.key in skip:
                continue
            for model in sim.models.values():
                if chk.model != "ANY" and model.mtype != chk.model:
                    continue
                base = Ctx(chk, sim, model, sims)
                if chk.packages:
                    if chk.per == "package":
                        units = [Ctx(chk, sim, model, sims, pkg=p) for f in chk.packages for p in model.pkgs(f)]
                    else:
                        units = [base] if any(model.pkgs(f) for f in chk.packages) else []
                else:
                    units = [base]
                for c in units:
                    flow = c.gwf
                    grid = (flow or model).grid
                    where = rel(sim.ws, root) + f" [{model.name}" + (f" {c.pkg.pname}" if c.pkg else "") + "]"
                    if grid not in chk.grids and not (grid == "?" and flow is None):
                        if not chk.packages and any(o is not chk and o.model == chk.model and not o.packages
                                                    and grid in o.grids for o in REGISTRY):
                            continue                   # another base check reads this grid (gwf: DIS, disv: DISV)
                        jobs.append(Job(chk, sim.ws, [], [], where, [], skip=f"{Path(chk.script).name} reads "
                                        f"{', '.join(chk.grids)} grids only; this model is {grid}: not checked "
                                        "automatically"))
                        continue
                    r = chk.runs(c)
                    if isinstance(r, Skip):
                        jobs.append(Job(chk, sim.ws, [], [], where, c.notes, skip=r.reason))
                        continue
                    for run in r:
                        key = (chk.key, str(run.ws.resolve()), tuple(run.args))
                        if key in seen:
                            continue
                        seen.add(key)
                        jobs.append(Job(chk, run.ws, run.args, passes.get(chk.key, []),
                                        rel(run.ws, root) + where[where.index(" ["):], c.notes))
                        for cond, args, why in chk.hints:
                            try:
                                ok = cond(c)
                            except Exception:          # noqa: BLE001  a hint must never break the run
                                ok = False
                            if ok:
                                hints.append((chk, run, args, why))
    return jobs, hints


def execute(job: Job, timeout: float) -> Job:
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1")
    try:
        p = subprocess.run(job.cmd, capture_output=True, text=True, env=env, timeout=timeout)
        job.rc, job.out, job.err = p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired as e:
        job.rc, job.out, job.err = -1, (e.stdout or b"").decode(errors="replace") if isinstance(e.stdout, bytes) \
            else (e.stdout or ""), f"timeout after {timeout:.0f} s"
    return job


def shortcmd(job_or_script, ws: Path, args: list) -> str:
    script = SKILLS / (job_or_script.script if isinstance(job_or_script, Check) else job_or_script)
    try:
        s = os.path.relpath(script)
    except ValueError:
        s = str(script)
    if s.startswith("../../"):
        s = str(script)
    w = os.path.relpath(ws)
    if w.startswith("../../"):
        w = str(ws)
    return " ".join(["python", s, shlex.quote(w), *(shlex.quote(a) for a in args)])


def describe(sim: Sim, root: Path) -> list[str]:
    out = [f"  {rel(sim.ws, root)}/  " + ("" if sim.ran else "(NOT RUN: no mfsim.lst)")
           + ("" if not sim.ran or sim.normal else "(mfsim.lst: no Normal termination)")]
    for m in sim.models.values():
        pk = " ".join(p.ftype[:-1] if p.ftype.endswith("6") else p.ftype for p in m.packages
                      if p.ftype not in MODEL_GRIDS)
        out.append(f"      {m.mtype} {m.name:<10} {m.grid:<6} {pk}")
    for et, _, m1, m2 in sim.exchanges:
        out.append(f"      exchange {et} {m1.lower()} <-> {m2.lower()}")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog="checks: " + ", ".join(c.key for c in REGISTRY))
    ap.add_argument("ws", type=Path)
    ap.add_argument("--pass", dest="passes", action="append", default=[], metavar="KEY:ARGS",
                    help="extra arguments for check KEY, e.g. maw:--allow-reduction (repeatable)")
    ap.add_argument("--skip", action="append", default=[], metavar="KEY")
    ap.add_argument("--jobs", "-j", type=int, default=1)
    ap.add_argument("--timeout", type=float, default=1800.0, help="seconds per check run")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args(argv)

    keys = {c.key for c in REGISTRY}
    passes: dict[str, list] = {}
    for p in a.passes:
        k, sep, rest = p.partition(":")
        if not sep or k not in keys:
            ap.error(f"--pass {p!r}: use KEY:ARGS with KEY one of {sorted(keys)}")
        passes.setdefault(k, []).extend(shlex.split(rest))
    for k in a.skip:
        if k not in keys:
            ap.error(f"--skip {k!r}: KEY must be one of {sorted(keys)}")

    root = a.ws.resolve()
    if not root.is_dir():
        print(f"[FAIL] {a.ws} is not a folder")
        print("check_all: 0 check runs: 0 PASS, 1 FAIL -> FAIL")
        return 1
    sims = [load_sim(p) for p in find_sims(root)]
    print(f"check_all {root}")
    if not sims:
        print("[FAIL] no mfsim.nam in WS or its subfolders (3 levels): nothing to check")
        print("check_all: 0 check runs: 0 PASS, 1 FAIL -> FAIL")
        return 1
    print(f"Layout: {len(sims)} simulation(s)")
    for s in sims:
        print("\n".join(describe(s, root)))

    jobs, hints = plan(root, sims, passes, set(a.skip))
    notrun = [s for s in sims if not s.ran]
    used = {j.check.key for j in jobs if not j.skip}
    for k in passes:
        if k not in used:
            print(f"  NOTE: --pass {k}:... given, but no {k} check applies to this workspace")

    if a.dry_run:
        print("\nPlanned checks (dry run):")
        for j in jobs:
            print(f"  [{j.check.key}] " + (f"SKIP {j.skip}" if j.skip else shortcmd(j.check, j.ws, j.args + j.extra)))
        return 0

    todo = [j for j in jobs if not j.skip]
    with ThreadPoolExecutor(max_workers=max(1, a.jobs)) as ex:
        list(ex.map(lambda j: execute(j, a.timeout), todo))

    # ---------------------------------------------------------------- report, grouped by check
    npass = nfail = nwarn = ninfo = nlskip = 0
    for chk in REGISTRY:
        group = [j for j in jobs if j.check is chk]
        if not group:
            continue
        print("\n" + "=" * 100 + f"\n{Path(chk.script).name}  ({chk.key}-builder)\n" + "=" * 100)
        for j in group:
            if j.skip:
                print(f"--- {j.where}\n[SKIP] {j.skip}")
                continue
            print(f"--- {j.where}: {shortcmd(chk, j.ws, j.args + j.extra)}")
            for n in dict.fromkeys(j.notes):
                print(f"  NOTE: {n}")
            body = j.out.rstrip()
            if body:
                print(body)
            if j.status == "ERROR" or "Traceback" in j.err:
                tail = (j.err.strip().splitlines() or ["(no stderr)"])[-12:]
                what = "without a verdict" if j.status == "ERROR" else "after its FAIL lines (later checks not made)"
                print(f"[ERROR] {Path(chk.script).name} exited {j.rc} {what}:\n    " + "\n    ".join(tail))
            npass += j.count("PASS")
            nfail += j.count("FAIL")
            nwarn += j.count("WARN")
            ninfo += j.count("INFO")
            nlskip += j.count("SKIP")
            print(f"--> {j.status}  ({j.tally()})")

    for s in notrun:
        print(f"\n[FAIL] {rel(s.ws, root)}: mfsim.lst missing, the simulation was not run; no check was made")
        nfail += 1

    # ---------------------------------------------------------------- summary
    print("\n" + "=" * 100 + "\nSUMMARY\n" + "=" * 100)
    w = max((len(j.where) for j in jobs), default=10)
    for j in jobs:
        extra = f"  (extra: {' '.join(j.extra)})" if j.extra else ""
        detail = j.skip[:70] + "..." if j.skip and len(j.skip) > 70 else j.skip
        print(f"  {Path(j.check.script).name:<14} {j.where:<{w}}  {j.status:<5} "
              + (detail if j.skip else j.tally().lower()) + extra)
        for l in j.out.splitlines():
            if l.startswith("[FAIL]"):
                print(f"  {'':<14} {'':<{w}}        {l[:150]}")

    if hints:
        print("\nOptional analytical / intent checks. These parameters cannot be read from the model: run the\n"
              "options that fit the problem, appended to the command above them (CAPITALS = your values), or\n"
              "rerun this script with --pass KEY:\"OPTION\". A FAIL of these must be fixed or reported.")
        last = None
        for chk, run, args, why in hints:
            base = shortcmd(chk, run.ws, run.args)
            if base != last:
                print(f"  {base}")
                last = base
            print(f"      {args:<58} # {why}")

    nerr = sum(j.status == "ERROR" for j in jobs)
    nskip = sum(j.status == "SKIP" for j in jobs)
    verdict = "FAIL" if nfail else ("ERROR" if nerr else ("PASS" if todo else "NOTHING CHECKED"))
    print(f"\ncheck_all: {len(todo)} check runs: {npass} PASS, {nfail} FAIL, {nwarn} WARN, {ninfo} INFO, {nlskip} SKIP "
          f"lines; {nskip} checks skipped, {nerr} errors -> {verdict}")
    if not nfail and (nwarn or nlskip):
        print("  (no FAIL: WARN lines are worth a look, SKIP lines name an output or option that would let the check run)")
    return 1 if nfail else (2 if nerr or not todo else 0)


if __name__ == "__main__":
    sys.exit(main())
