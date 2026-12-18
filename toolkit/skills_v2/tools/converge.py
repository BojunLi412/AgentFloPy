"""Numerical-robustness test of a finished MF6 run: does the result change when the time steps are halved, when the
solver closes 100 times tighter, when (triggered) the GWF formulation is switched to Newton, or (--extend) when the
last stress period runs twice as long? MF6 ends with "Normal termination" in all these cases; this test reruns the
model on copies and measures the change. Exit code 1 only if a test FAILs.

Usage:
  python skills_v2/tools/converge.py SIM_OR_WS [--sim DIR]... [--extend] [--cell K,I,J]... [--times ends|all]
                         [--budget-s 300] [--jobs 2] [--exe MF6] [--only time,newton,solver,extend] [--max-sims 4]
                         [--all-sims]
                         [--warn 0.0075] [--fail 0.15] [--warn-other 0.05] [--fail-other 0.15]
                         [--scratch DIR] [--keep] [--json OUT]
  import converge; R = converge.test_sim(SIM_DIR, extend=False, budget_s=300, cells=None)   (raw numbers)
                   lines = converge.verdict(R)                                             (tagged lines)

SIM_OR_WS is a simulation folder (mfsim.nam) or a workspace holding several: then the simulations are chosen as
finish_gate.py chooses its answer sources (the last one run before answer.json, plus every recently run one of
another kind); --all-sims tests all --max-sims candidates, --sim DIR names them. The solver's files are never
changed and nothing is written next to them: the files the simulation reads (name and package files, OPEN/CLOSE,
TS / TAS / OBS / SPC / TAB files, binary inputs such as an FMI budget file) are copied to a scratch folder (default:
a new folder in the system temp dir, removed at the end; --keep keeps it) and every run is made there. CHF / OLF /
SWF models run with the MF6 develop build ($MF6_DEVELOP, as the chf / olf skills), others with --exe, $MF6_EXE,
<repo>/.bin/mf6 or the mf6 next to python.

The runs (every variant is compared with a fresh "baseline" run of the unchanged copy)
  time    finer time steps: every transient stress period gets 2 x NSTP steps with multiplier sqrt(TSMULT), so every
          step is split in two (the largest step x0.50 at TSMULT 1, x0.52 at 1.2) and every baseline time exists in
          the finer run. Steady-state periods are left alone (a period is transient when a flow model's STO does not
          mark it STEADY-STATE, or a GWT / GWE model has MST / EST). OC "SAVE .. FIRST / FREQUENCY n / STEPS .."
          lines are rewritten so that the same times are saved. Skipped when no period is transient, or with ATS.
  solver  tighter closure: OUTER_DVCLOSE, INNER_DVCLOSE and INNER_RCLOSE of every IMS file divided by 100,
          OUTER_MAXIMUM / INNER_MAXIMUM doubled (at least 100 / 300), CONTINUE so that a step that cannot meet them
          does not stop the run. Criteria the file does not give are the defaults of its COMPLEXITY (checked
          against the MF6 6.8.1 listing). A criterion is not pushed below 1e-10 x the largest value of the variable
          (DVCLOSE) or 1e-10 x the largest budget rate in the model listing (RCLOSE; unknown: only RCLOSE >= 1e-4
          is tightened), and one that cannot be tightened 10 x is left alone; when none can: [INFO] "already at the
          limit", no run.
  newton  formulation, TRIGGERED only (newton_check.py, read from the baseline's own output, no extra run): a GWF
          model without NEWTON in which a convertible cell that started wet ends dry (named first when in or next
          to the column of a pumping WEL / MAW cell), or a MAW connection in a convertible cell whose top is above
          the cell head or the well-bore head (MF6's standard formulation takes the MAW saturation from the mean of
          the two heads, Newton from the higher). Then the copy is rerun with NEWTON UNDER_RELAXATION and IMS
          settings that suit Newton (BICGSTAB; DBD under-relaxation and backtracking where the file has none; the
          closure criteria unchanged); nothing else changes. Not triggered, or already Newton: [INFO], no run.
  extend  (--extend) a copy of the last stress period (same length and stresses, equal steps no longer than its
          largest step) is appended; the final state is compared with the baseline's. For answers that are meant to
          be steady-state values read from a transient run. Skipped when the last period is steady state.
  a reference run (one step of 1e-6 of the first transient period, or the steady periods before it) gives the
  state at the START of the transient, from which every change is measured.

What is compared, and how it is scaled
  Every dependent variable the simulation saves (OC and advanced-package HEAD / CONCENTRATION / TEMPERATURE /
  STAGE FILEOUT, read with flopy.utils.HeadFile) at every saved (period, step) present in both runs, and every
  continuous OBS csv (rows matched by time step). d = |variant - baseline| at a cell and time is divided by a scale,
  never by the absolute head:
    heads, stages,  the change at THAT cell since the start of the transient (for heads: the drawdown there), but
    OBS columns     not less than FLOOR = 10 % of the largest change of the run (cells that hardly respond do not
                    count). OBS flow columns: their size, not less than 10 % of the largest of that type.
    concentration,  the largest change of the run (FLOOR_TRANSPORT = 1: a front that moves slightly makes large
    temperature     local changes at its edge that answers rarely depend on; --cell judges one cell by its own)
    no signal       (a field that does not change with time, e.g. steady heads under transient transport) the
                    range of the field (largest minus smallest value); a constant field is not judged. In the
                    formulation test, a MAW / LAK / SFR head or stage file with no scale of its own (one well, one
                    time) is scaled by the head range of its model.
  --cell K,I,J (1-based; DISV K,ICELL2D; DISU NODE; repeatable): only these cells, each scaled by its own change
  (down to 1 % of the largest), OBS files left out: use it for the cell your answer is read at.
  Judged times (--times ends, default): the end of every stress period, without the first 4 time steps after the
  start of the transient (the first implicit steps are always inaccurate and nobody reads an answer there) unless
  the run ends there. --times all: every saved time with the same exception; a larger FAIL-level change inside a
  period is printed as [INFO].
  For the time test the error of the run itself is about TWICE the change (first-order time stepping; measured
  below: 1.8 x median), for the solver test about equal to it (1.0 x).

Tags and thresholds (exit code 1 only on FAIL)
  [FAIL] heads and stages (fields; HEAD / DRAWDOWN / STAGE OBS columns): change >= 15 % (--fail); concentration /
         temperature fields and the other OBS types: >= 15 % (--fail-other)
  [WARN] heads and stages: >= 0.75 % (--warn); concentration / temperature fields and other OBS types: >= 5 %
         (--warn-other); a run whose own time steps did not converge (CONTINUE)
  [WARN] formulation: the Newton rerun differs from the run beyond the WARN thresholds (never FAIL: the formulation
         is a modelling choice). The message gives the change, where and when, the triggers and the cells that
         are dry only in the run, and asks the solver to choose the formulation for a physical reason tied to the
         request (water table crossing a layer boundary / cells that must keep conducting, cells that must drop
         out, the documented MAW saturation rule) and to state the choice and the reason; never a starting head.
  [INFO] a test that passed, with its largest change and run time; a test not needed ("already at the limit",
         formulation not triggered)
  [SKIP] a test not made, with the reason: no transient period, ATS, the time budget, a variant run that failed, a
         run that did not end normally, a plain rerun of the copied files that fails (e.g. a run driven through
         the MF6 API), no saved output
  --budget-s (default 300 s per call, shared by its simulations) covers all runs: a variant starts only if its
  expected run time fits in what is left (time: the step ratio x 1.05, ~2 x the baseline; extend: 1 + its added
  steps; solver: 1.3 x, the p90 measured), is stopped when the budget ends or after 4 x its expected time (+10 s),
  and a simulation whose own last run took longer than the budget is not rerun. --jobs (default 2) runs at a time.

Threshold evidence (scratch/converge_eval: run_eval.py, analyze.py, results.json, SUMMARY.txt; MF6 6.8.1, no model
calls). All 798 runs of the six bench3 conditions on the 133 development tasks (693 graded right by
harness/grade.py, 92 wrong, 13 without an answer); 936 answer-source simulations, 753 rerun and tested.
  - Right runs carry real time-step sensitivity where the task prescribes the steps and its key was computed with
    them (heads: HPK03 12.3 % with 2-h storm steps, HPK06 5.0 %, MPK05 3.9 %, HPT03 2.3 %; temperature: EHT02
    3.0 % of the largest change with its 200 prescribed steps). The FAIL level sits above all of them, the WARN
    level so that < 5 % of the right runs are flagged: WARN or FAIL on right runs 32 / 693 (4.6 %; 3 of them are
    the HFL02 runs below, which are real), FAIL 0 / 693; on wrong runs 5 / 92 and 1 / 92 (the bench3 wrong
    answers come from units, defaults, packages, not from time steps: they are not this test's target).
    Head WARN 0.5 % -> 36 right runs flagged by heads alone, 1 % -> 22 (HFL02 lost); concentration WARN 2 % (of
    the largest change) -> 10, 5 % -> 3; scaling concentrations by the cell's own change (floor 0.1) instead ->
    40 right runs at 2 %.
  - HFL02 (pumping-test calibration; text: "e.g. 30 steps with a multiplier of 1.2"): the three runs with 30 steps
    x 1.2 change the head by 0.94 % of the drawdown there -> WARN (rerun: the drawdown at OBS-W is 0.72100 m,
    0.72727 m with the halved steps, 0.73285 m converged: error 11.9 mm, 1.6 %, 1.9 x the change; K 11 % off);
    the three runs with 1600 - 2000 steps: 0.004 - 0.022 % -> ok. The key was computed with the 30-step example.
  - Known-coarse runs (each right transient run rerun with 4 / 8 / 16 x fewer steps; true error = against the
    original run): heads with a true error >= 2 %: 72 / 72 flagged, < 0.5 %: 0 / 90; concentrations /
    temperatures >= 10 % of the largest change: 32 / 37, 0.5 - 10 %: 0 / 70 (the cost of the 5 % WARN). True
    error / reported change: median 1.6 - 1.9 ("about twice").
  - Known-loose runs (IMS criteria x 1e4 / 1e6 / 1e8): heads >= 2 %: 126 / 130 flagged, < 0.5 %: 0 / 590; true /
    reported 1.0. On the bench3 runs themselves the solver test flagged no right run (0 / 693) and 1 wrong one;
    299 simulations were already at the limit of the arithmetic (no run).
  - Known-unsteady runs (--extend; the last period of the right runs of the steady-state tasks cut to 1e-4 - 0.1
    of its length): true distance >= 5 %: 58 / 58 flagged, < 0.5 %: 0 / 60. On the bench3 runs of those tasks
    --extend flagged 0 / 54 right and 0 / 10 wrong runs (largest change 0.13 %): they were all run to steady
    state; MTR05 sonnet55_v25_nh is steady too (change 4e-12): its wrong nitrate comes from the lagoon inflow
    carrying 40 mg/L into the nitrate model, not from the run length.
  - Cost (compute node, 4 run folders at a time): per tested simulation median 10.5 s, mean 62 s, p90 201 s, max
    303 s (budget 300 s); about 2.7 x the baseline run (p90 3.3 x).
  - Formulation (all 798 runs; a GWF model already on NEWTON in 145): triggered in 13 / 693 right runs (1.9 %) and
    4 / 92 wrong runs; WARN in 9 right (1.3 %) and 2 wrong runs, the two HPK01 runs without Newton (MAW well-bore
    head 14.0905 -> 14.6971 m, key 14.697, tolerance 0.05); the formulations agreed in 4 triggered runs (HPT04),
    2 reruns did not fit the budget. Right-run WARNs: HPK06 x4 and MPK07 x2 (MAW heads 1.2 - 3.0 % of their
    drawdown; the answers are other quantities), HSP06 (357 cells dry under the standard formulation, a head
    10.7 m apart), HFL05 (two cells beside a well dry, 5.0 m apart between them), HPK01 opus_bare (its last run
    was its own no-Newton comparison; its answer used Newton). Newton rerun: median 1.6 s, max 86 s.

Known limits
  - It judges the saved fields and OBS series, not the answer: an answer read at a cell that hardly changes, a
    budget or a flow is judged only through them (--cell narrows it), and a fitted parameter moves several times
    more than the head it is fitted to (HFL02: 0.94 % of the drawdown -> 11 % in K).
  - Space is not tested (no grid refinement), nor PRT particle tracks (no dependent variable: [SKIP]) or budgets.
  - Halving once shows that the steps matter, not what the converged value is: refine until the test passes.
  - Many tasks prescribe their time steps (and their keys were computed with them): a WARN there is information,
    not a reason to deviate from the prescription.
  - A run driven through the MF6 API, or a simulation whose files changed after its run, is rerun as a plain MF6
    run of the files on disk; one that reads another simulation's binary output (FMI) keeps that file as it is
    (a transient flow file then makes the finer or the longer run stop: [SKIP]).
  - Concentrations of GWT cells whose GWF cell is dry (e.g. the unsaturated layers of a UZF / UZT column) are
    compared like any other and can jump between 0 and a value (MPK09: 3 runs flagged that way).
  - The formulation test starts only on its two triggers (dried cells, MAW saturation); other differences between
    the formulations in unconfined flow (e.g. across an HFB, hfb P7) are not looked for, and a run already on
    NEWTON is not rerun with the standard formulation. Heads that the Newton run keeps below a cell bottom are
    compared like any other.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parents[1]
NORMAL = "Normal termination of simulation"

WARN_REL = 0.0075          # heads and stages (fields; HEAD / DRAWDOWN / STAGE OBS columns): [WARN] from this change
FAIL_REL = 0.15            # ... [FAIL] from this one
WARN_OTHER = 0.05          # concentration / temperature fields, and OBS columns of every other type: [WARN] from
FAIL_OTHER = 0.15          # ... [FAIL] from
HEADLIKE = ("HEAD", "DRAWDOWN", "STAGE")
FLOOR = 0.1                # heads, stages, OBS columns: a cell's own change is the scale, down to this fraction
                           # of the largest change of the run
FLOOR_TRANSPORT = 1.0      # concentration / temperature fields: the largest change of the run is the scale
FLOOR_CELL = 0.01          # --cell: the named cell's own change is the scale (down to 1 % of the largest change)
SCOPE = "ends"             # judged times: "ends" (the end of every stress period) or "all" (every saved time)
SCOPES = ("all", "ends")
EARLY = 4                  # the first EARLY time steps after the start of the transient are never judged
SIGNAL = 1e-3              # largest change / range below this: no time signal, the range is the scale
FLAT = 1e-6                # change and range both below FLAT x the largest value: a constant, never judged
SOLVER_COST = 1.3          # expected run time of the solver variant, in baseline run times (time / extend: by steps)
SLOW = 4.0                 # a variant is stopped after SLOW x its expected run time (+ 10 s)
MIN_TIGHTER = 10.0         # a closure criterion that the limits let tighten by less than this is left alone
ORDER = ("time", "newton", "extend", "solver")
NEWTON_COST = 2.0          # expected run time of the Newton rerun, in baseline run times
NEWTON_IMS = {             # IMS NONLINEAR settings for the Newton rerun where the file has none (MF6 COMPLEX values)
    "UNDER_RELAXATION": "DBD", "UNDER_RELAXATION_THETA": "0.8", "UNDER_RELAXATION_KAPPA": "0.0001",
    "UNDER_RELAXATION_GAMMA": "0.0", "UNDER_RELAXATION_MOMENTUM": "0.0", "BACKTRACKING_NUMBER": "20",
    "BACKTRACKING_TOLERANCE": "1.05", "BACKTRACKING_REDUCTION_FACTOR": "0.1", "BACKTRACKING_RESIDUAL_LIMIT": "0.002"}
DEPVARS = ("HEAD", "CONCENTRATION", "TEMPERATURE", "STAGE")
FLOW_MODELS = ("GWF6", "SWF6", "CHF6", "OLF6")
ADVANCED = ("LAK6", "SFR6", "MAW6", "UZF6", "LKT6", "SFT6", "MWT6", "UZT6", "LKE6", "SFE6", "MWE6", "UZE6")
IMS_DEFAULTS = {            # mf6io, IMS: values of each COMPLEXITY (used for what the IMS file does not give)
    "SIMPLE": {"OUTER_DVCLOSE": 1e-3, "OUTER_MAXIMUM": 25, "INNER_MAXIMUM": 50, "INNER_DVCLOSE": 1e-3,
               "INNER_RCLOSE": 0.1},
    "MODERATE": {"OUTER_DVCLOSE": 1e-2, "OUTER_MAXIMUM": 50, "INNER_MAXIMUM": 100, "INNER_DVCLOSE": 1e-2,
                 "INNER_RCLOSE": 0.1},
    "COMPLEX": {"OUTER_DVCLOSE": 1e-1, "OUTER_MAXIMUM": 100, "INNER_MAXIMUM": 500, "INNER_DVCLOSE": 1e-1,
                "INNER_RCLOSE": 0.1},
}
NEST = ("a", "b", "c")      # the copy lives 3 folders deep in the scratch folder, so "../x" paths stay inside it
MAX_TIMES = 150             # saved times compared per file (period ends first, the rest evenly spaced)
BIG_COPY = 4 << 30          # input files above this total size are not copied: [SKIP]


# ================================================================================================
# MF6 text input
# ================================================================================================
def _strip(line: str) -> str:
    return re.split(r"[#!]", line, maxsplit=1)[0].rstrip()


def _tok(line: str) -> list[str]:
    s = _strip(line).strip()
    if not s:
        return []
    if "'" in s or '"' in s:
        try:
            return shlex.split(s, posix=True)
        except ValueError:
            pass
    return s.replace(",", " ").split()


def _num(s):
    try:
        return float(str(s).replace("d", "e").replace("D", "e"))
    except (ValueError, AttributeError):
        return None


def _lines(path: Path) -> list[str]:
    try:
        return path.read_text(errors="replace").splitlines()
    except OSError:
        return []


def _blocks(lines: list[str]) -> list[tuple]:
    """[(NAME, header tokens after the name, index of the BEGIN line, index of the END line)]."""
    out, cur = [], None
    for i, l in enumerate(lines):
        s = l.lstrip()[:6].upper()
        if s.startswith("BEGIN"):
            t = _tok(l)
            if len(t) > 1 and t[0].upper() == "BEGIN":
                cur = (t[1].upper(), t[2:], i)
        elif s.startswith("END") and cur is not None:
            t = _tok(l)
            if t and t[0].upper() == "END":
                out.append((*cur, i))
                cur = None
    return out


def _is_binary(path: Path) -> bool:
    try:
        with open(path, "rb") as f:
            return b"\0" in f.read(4096)
    except OSError:
        return False


def _norm(p: str) -> str:
    return os.path.normpath(p.replace("\\", "/"))


@dataclass
class Model:
    mtype: str
    nam: str
    name: str
    pkgs: list = field(default_factory=list)            # (FTYPE, file, pname)
    grid: str = ""                                       # DIS6 / DISV6 / DISU6
    lst: str = ""                                        # listing file (default <name>.lst)

    def ftypes(self) -> set:
        return {p[0] for p in self.pkgs}


@dataclass
class Layout:
    """What a simulation reads and writes, from its input files (paths as written, relative to the folder)."""
    path: Path
    tdis: str | None = None
    models: list = field(default_factory=list)
    solutions: list = field(default_factory=list)       # (SLNTYPE, file, [model names])
    inputs: dict = field(default_factory=dict)          # file -> size (every file the run reads)
    outdirs: set = field(default_factory=set)           # folders of the output files
    outputs: set = field(default_factory=set)           # output files (FILEOUT, LIST)
    dv: list = field(default_factory=list)              # {"file", "var", "model", "pkg", "grid"}
    obs: list = field(default_factory=list)             # {"file", "model", "types": {NAME: TYPE}}
    oc: list = field(default_factory=list)              # OC files
    problems: list = field(default_factory=list)        # reasons the simulation cannot be tested on a copy
    missing: list = field(default_factory=list)


def read_layout(sim: Path) -> Layout:
    """Follow every file reference from mfsim.nam (name files, packages, FILEIN, OPEN/CLOSE) and list the outputs."""
    L = Layout(sim)
    todo = [("mfsim.nam", "SIM", None)]                 # (file, role, model)
    seen = set()

    def add(fname: str, role: str, model, scan: bool = True):
        if os.path.isabs(fname):
            if role != "DATA":
                L.problems.append(f"absolute path {fname} ({role.lower()}): only simulations with relative paths "
                                  "can be copied")
            return
        f = _norm(fname)
        if f.split(os.sep).count("..") > len(NEST):
            L.problems.append(f"path {fname} leaves the simulation folder by more than {len(NEST)} levels")
            return
        if f in seen:
            return
        seen.add(f)
        p = sim / f
        if not p.is_file():
            L.missing.append(f)
            return
        L.inputs[f] = p.stat().st_size
        if scan and role != "DATA":
            todo.append((f, role, model))

    def out(fname: str):
        if os.path.isabs(fname):
            L.problems.append(f"absolute output path {fname}: it would be overwritten by a test run")
            return
        f = _norm(fname)
        if f.split(os.sep).count("..") > len(NEST):
            L.problems.append(f"output path {fname} leaves the simulation folder by more than {len(NEST)} levels")
            return
        L.outdirs.add(os.path.dirname(f))
        L.outputs.add(f)

    add("mfsim.nam", "SIM", None, scan=False)
    while todo:
        f, role, model = todo.pop(0)
        p = sim / f
        if _is_binary(p):
            continue
        lines = _lines(p)
        blk = ""
        for l in lines:
            u = l.upper()
            s = u.lstrip()
            if s.startswith("BEGIN"):
                t = _tok(l)
                blk = t[1].upper() if len(t) > 1 else ""
                if "FILEOUT" not in u:
                    continue
            elif s.startswith("END"):
                blk = ""
                continue
            named = role in ("SIM", "NAM") and blk in ("TIMING", "MODELS", "EXCHANGES", "SOLUTIONGROUP", "PACKAGES")
            if not named and "FILE" not in u and "OPEN" not in u and not (role == "NAM" and "LIST" in u):
                continue
            t = _tok(l)
            if not t:
                continue
            up = [x.upper() for x in t]
            if role == "SIM" and blk == "TIMING" and up[0] == "TDIS6" and len(t) > 1:
                L.tdis = _norm(t[1])
                add(t[1], "TDIS", None)
                continue
            if role == "SIM" and blk == "MODELS" and len(t) > 2:
                m = Model(up[0], _norm(t[1]), t[2])
                L.models.append(m)
                add(t[1], "NAM", m)
                out(str(Path(t[1]).with_suffix(".lst")))
                continue
            if role == "SIM" and blk == "EXCHANGES" and len(t) > 1:
                add(t[1], "EXG", None)
                continue
            if role == "SIM" and blk == "SOLUTIONGROUP" and len(t) > 1 and up[0] != "MXITER":
                L.solutions.append((up[0], _norm(t[1]), t[2:]))
                add(t[1], "SLN", None)
                continue
            if role == "NAM" and blk == "PACKAGES" and len(t) > 1:
                model.pkgs.append((up[0], _norm(t[1]), t[2] if len(t) > 2 else up[0][:-1]))
                add(t[1], "PKG:" + up[0], model)
                continue
            if role == "NAM" and blk == "OPTIONS" and up[0] == "LIST" and len(t) > 1:
                out(t[1])
                model.lst = _norm(t[1])
                continue
            for i, x in enumerate(up):
                if x == "FILEIN" and i + 1 < len(t):
                    key = up[i - 1] if i else ""
                    add(t[i + 1], "PKG:" + key if key.endswith("6") else "AUX", model)
                elif x == "FILEOUT" and i + 1 < len(t):
                    out(t[i + 1])
                    key = up[i - 1] if i else ""
                    ftype = role[4:] if role.startswith("PKG:") else ""
                    if blk == "OPTIONS" and key in DEPVARS and (ftype == "OC6" or ftype in ADVANCED):
                        L.dv.append({"file": _norm(t[i + 1]), "var": key, "model": model.name if model else "",
                                     "pkg": "" if ftype == "OC6" else ftype[:-1],
                                     "src": f})
                elif x in ("OPEN/CLOSE", "OPEN_CLOSE") and i + 1 < len(t):
                    add(t[i + 1], "DATA", model, scan=False)
        if role == "PKG:OC6":
            L.oc.append(f)
        if role == "PKG:OBS6":
            for csv, binary, types in read_obs(lines, sim):
                out(csv)
                if not binary:
                    L.obs.append({"file": _norm(csv), "model": model.name if model else "", "types": types})
    for f in L.outputs & set(L.inputs):                  # written by this run itself: not an input to copy
        del L.inputs[f]
    for m in L.models:                                   # grid kind, for cell names
        m.grid = next((p[0] for p in m.pkgs if p[0] in ("DIS6", "DISV6", "DISU6", "DIS2D6", "DISV2D6", "DISV1D6")),
                      "")
    return L


def read_obs(lines: list[str], sim: Path | None = None) -> list[tuple]:
    """[(csv file, binary?, {OBSNAME: OBSTYPE})] of the CONTINUOUS blocks of an OBS6 file."""
    res = []
    for name, hdr, i0, i1 in _blocks(lines):
        if name != "CONTINUOUS":
            continue
        up = [x.upper() for x in hdr]
        if "FILEOUT" not in up or up.index("FILEOUT") + 1 >= len(hdr):
            continue
        fname = hdr[up.index("FILEOUT") + 1]
        types = {}
        body = lines[i0 + 1:i1]
        for l in list(body):
            t = _tok(l)
            if len(t) > 1 and t[0].upper() in ("OPEN/CLOSE", "OPEN_CLOSE") and sim is not None:
                body += _lines(sim / _norm(t[1]))
        for l in body:
            t = _tok(l)
            if len(t) >= 2 and t[0].upper() not in ("OPEN/CLOSE", "OPEN_CLOSE"):
                types[t[0].upper()] = t[1].upper()
        res.append((fname, "BINARY" in up, types))
    return res


# ------------------------------------------------------------------------------------------------ TDIS
@dataclass
class Tdis:
    lines: list
    nper: int
    rows: list                                           # [perlen (text), nstp, tsmult]
    units: str
    ats: bool
    pd: tuple                                            # line indices of BEGIN / END perioddata
    nper_line: int

    def total_steps(self) -> int:
        return sum(r[1] for r in self.rows)


def read_tdis(sim: Path, rel: str) -> Tdis | None:
    lines = _lines(sim / rel)
    nper, rows, units, ats, pd, nper_line = 0, [], "", False, None, -1
    for name, _, i0, i1 in _blocks(lines):
        body = range(i0 + 1, i1)
        if name == "OPTIONS":
            for i in body:
                t = [x.upper() for x in _tok(lines[i])]
                if t and t[0] == "TIME_UNITS" and len(t) > 1:
                    units = t[1].lower()
                if t and t[0] == "ATS6":
                    ats = True
        elif name == "DIMENSIONS":
            for i in body:
                t = _tok(lines[i])
                if t and t[0].upper() == "NPER" and len(t) > 1:
                    nper, nper_line = int(float(t[1])), i
        elif name == "PERIODDATA":
            pd = (i0, i1)
            for i in body:
                t = _tok(lines[i])
                if not t:
                    continue
                if t[0].upper() in ("OPEN/CLOSE", "OPEN_CLOSE") and len(t) > 1:
                    ext = [_tok(x) for x in _lines(sim / _norm(t[1]))]
                    rows += [x for x in ext if len(x) >= 3]
                elif len(t) >= 3:
                    rows.append(t)
    try:
        rows = [[r[0], int(float(r[1])), float(_num(r[2]))] for r in rows[:nper]]
    except (TypeError, ValueError):
        return None
    if pd is None or nper < 1 or len(rows) != nper or any(_num(r[0]) is None for r in rows):
        return None
    return Tdis(lines, nper, rows, units, ats, pd, nper_line)


def write_tdis(td: Tdis, rows: list, out: Path):
    lines = list(td.lines)
    lines[td.nper_line] = f"  NPER  {len(rows)}"
    body = [f"  {r[0]}  {r[1]}  {r[2]!r}" for r in rows]
    out.unlink(missing_ok=True)
    out.write_text("\n".join(lines[:td.pd[0] + 1] + body + lines[td.pd[1]:]) + "\n")


def dt_max(perlen: float, nstp: int, m: float) -> float:
    """The largest time step of a stress period."""
    if nstp <= 1:
        return perlen
    if abs(m - 1.0) < 1e-12:
        return perlen / nstp
    try:
        d1 = perlen * (m - 1.0) / (m ** nstp - 1.0)
        return d1 * max(1.0, m ** (nstp - 1))
    except OverflowError:
        return perlen * (m - 1.0) / m


def transient_periods(L: Layout, nper: int) -> list[bool]:
    """For each stress period: does any model have storage in it (the result depends on the time steps)?"""
    flag = [False] * nper
    for m in L.models:
        ft = m.ftypes()
        if m.mtype in ("GWT6", "GWE6"):
            if ft & {"MST6", "EST6", "IST6"}:
                return [True] * nper
        elif m.mtype in FLOW_MODELS:
            for _, f, _ in [p for p in m.pkgs if p[0] == "STO6"]:
                lines = _lines(L.path / f)
                at = {}
                for name, hdr, i0, i1 in _blocks(lines):
                    if name != "PERIOD" or not hdr:
                        continue
                    try:
                        k = int(float(hdr[0]))
                    except ValueError:
                        continue
                    for l in lines[i0 + 1:i1]:
                        t = _tok(l)
                        if t and t[0].upper() in ("STEADY-STATE", "TRANSIENT"):
                            at[k] = t[0].upper() == "TRANSIENT"
                iss = False                              # MF6 default: transient until STEADY-STATE is read
                for k in range(1, nper + 1):
                    if k in at:
                        iss = not at[k]
                    flag[k - 1] |= not iss
    return flag


# ------------------------------------------------------------------------------------------------ OC, IMS
def refine_oc(lines: list[str], nper: int, fac: list[int]) -> list[str] | None:
    """OC file for a run whose period p has fac[p-1] times the steps: SAVE/PRINT FIRST, FREQUENCY n and STEPS ..
    are rewritten so the same TIMES are written. None when nothing has to change."""
    blocks = [(hdr, i0, i1) for name, hdr, i0, i1 in _blocks(lines) if name == "PERIOD" and hdr]
    per = {}
    for hdr, i0, i1 in blocks:
        try:
            per[int(float(hdr[0]))] = [t for t in (_tok(l) for l in lines[i0 + 1:i1]) if t]
        except ValueError:
            return None
    if not per or not any(len(t) > 2 and t[2].upper() in ("FIRST", "FREQUENCY", "STEPS")
                          for rows in per.values() for t in rows):
        return None
    head = lines[:min(i0 for _, i0, _ in blocks)]
    out, cur, last = list(head), None, None
    for p in range(min(per), nper + 1):
        cur = per.get(p, cur)
        f = fac[p - 1]
        if p not in per and f == last:
            continue
        last = f
        out.append(f"BEGIN period  {p}")
        for t in cur:
            how = t[2].upper() if len(t) > 2 else ""
            if f == 1 or how not in ("FIRST", "FREQUENCY", "STEPS"):
                out.append("  " + "  ".join(t))
            elif how == "FIRST":
                out.append(f"  {t[0]}  {t[1]}  STEPS  {f}")
            else:
                try:
                    out.append(f"  {t[0]}  {t[1]}  {how}  " + "  ".join(str(int(float(x)) * f) for x in t[3:]))
                except ValueError:
                    return None
        out.append(f"END period  {p}")
        out.append("")
    return out


def tighten_ims(lines: list[str], factor: float, vmax: float | None, qtot: float | None = None) -> tuple:
    """IMS file with the closure criteria divided by factor and the iteration limits raised.
    Returns (lines, {NAME: (old, new)}). Criteria are not pushed where rounding makes them unreachable (the solver
    would then run to its iteration limit in every step): vmax = largest |value| of the variables it solves
    (DVCLOSE >= 1e-10 vmax); qtot = largest budget rate of its models (INNER_RCLOSE >= 1e-10 qtot; unknown, or an
    RCLOSE option other than STRICT: INNER_RCLOSE is tightened only when it is >= 1e-4)."""
    blocks = {name: (i0, i1) for name, _, i0, i1 in _blocks(lines)}
    cx = "SIMPLE"
    if "OPTIONS" in blocks:
        for l in lines[blocks["OPTIONS"][0] + 1:blocks["OPTIONS"][1]]:
            t = [x.upper() for x in _tok(l)]
            if len(t) > 1 and t[0] == "COMPLEXITY" and t[1] in IMS_DEFAULTS:
                cx = t[1]
    cur = dict(IMS_DEFAULTS[cx])
    where, extra = {}, {}
    alias = {"OUTER_HCLOSE": "OUTER_DVCLOSE", "INNER_HCLOSE": "INNER_DVCLOSE"}
    for b in ("NONLINEAR", "LINEAR"):
        if b not in blocks:
            continue
        for i in range(blocks[b][0] + 1, blocks[b][1]):
            t = _tok(lines[i])
            if len(t) > 1:
                k = alias.get(t[0].upper(), t[0].upper())
                if k in cur and _num(t[1]) is not None:
                    cur[k], where[k], extra[k] = _num(t[1]), i, t[2:]
    floor = 1e-10 * vmax if vmax else 0.0
    rc = cur["INNER_RCLOSE"]
    plain = not extra.get("INNER_RCLOSE") or extra["INNER_RCLOSE"][0].upper() == "STRICT"
    if qtot and plain:
        rc_new = max(rc / factor, min(rc, 1e-10 * qtot))
    else:
        rc_new = rc / factor if rc >= 1e-4 else rc
    new = {"OUTER_DVCLOSE": max(cur["OUTER_DVCLOSE"] / factor, min(floor, cur["OUTER_DVCLOSE"])),
           "INNER_DVCLOSE": max(cur["INNER_DVCLOSE"] / factor, min(floor, cur["INNER_DVCLOSE"])),
           "INNER_RCLOSE": rc_new,
           "OUTER_MAXIMUM": int(max(2 * cur["OUTER_MAXIMUM"], 100)),
           "INNER_MAXIMUM": int(max(2 * cur["INNER_MAXIMUM"], 300))}
    for k in ("OUTER_DVCLOSE", "INNER_DVCLOSE", "INNER_RCLOSE"):   # less than 10 x tighter: not worth a run, left as is
        if new[k] > cur[k] / MIN_TIGHTER:
            new[k] = cur[k]
    out = list(lines)
    add = {"NONLINEAR": [], "LINEAR": []}
    for k, v in new.items():
        txt = f"  {k}  {v:d}" if isinstance(v, int) else f"  {k}  {v:.8E}"
        if k in where:
            out[where[k]] = txt + "".join(f"  {x}" for x in extra[k])
        else:
            add["NONLINEAR" if k.startswith("OUTER") else "LINEAR"].append(txt)
    for b in sorted(add, key=lambda b: -blocks.get(b, (0, 0))[1]):       # last block first: line numbers stay valid
        if not add[b]:
            continue
        if b in blocks:
            out[blocks[b][1]:blocks[b][1]] = add[b]
        else:
            out += [f"BEGIN {b.lower()}", *add[b], f"END {b.lower()}", ""]
    return out, {k: (cur[k], new[k]) for k in new}


def _block_keys(lines: list[str], block: str) -> tuple[tuple, dict]:
    """((BEGIN index, END index), {KEY: line index}) of one block (the first of its name)."""
    b = next(x for x in _blocks(lines) if x[0] == block)
    keys = {}
    for i in range(b[2] + 1, b[3]):
        t = _tok(lines[i])
        if t:
            keys.setdefault(t[0].upper(), i)
    return (b[2], b[3]), keys


def _ims_newton(lines: list[str]) -> tuple[list[str], bool, bool]:
    """IMS lines (with NONLINEAR and LINEAR blocks) made to suit Newton: BICGSTAB; DBD under-relaxation and
    backtracking (NEWTON_IMS) where none is set. Returns (lines, had under-relaxation, had backtracking)."""
    lines = list(lines)
    (b0, b1), keys = _block_keys(lines, "LINEAR")
    if "LINEAR_ACCELERATION" in keys:
        lines[keys["LINEAR_ACCELERATION"]] = "  LINEAR_ACCELERATION  BICGSTAB"
    else:
        lines.insert(b1, "  LINEAR_ACCELERATION  BICGSTAB")
    (b0, b1), keys = _block_keys(lines, "NONLINEAR")
    ur = keys.get("UNDER_RELAXATION")
    has_ur = ur is not None and (_tok(lines[ur]) + ["NONE"])[1].upper() != "NONE"
    has_bt = "BACKTRACKING_NUMBER" in keys
    if ur is not None and not has_ur:
        del lines[ur]                                        # UNDER_RELAXATION NONE: replaced below
    (b0, b1), keys = _block_keys(lines, "NONLINEAR")
    lines[b1:b1] = [f"  {k}  {v}" for k, v in NEWTON_IMS.items()
                    if (k.startswith("UNDER") and not has_ur) or (k.startswith("BACK") and not has_bt)]
    return lines, has_ur, has_bt


def newtonize(ws: Path, L: Layout, models: list) -> str:
    """Switch the GWF models `models` of the copy ws to NEWTON UNDER_RELAXATION and make the IMS files that solve them
    suit Newton: BICGSTAB, DBD under-relaxation and backtracking where the file sets none, at least 100 outer / 300
    inner iterations; closure criteria unchanged (written out explicitly). Nothing else changes."""
    names = {m.upper() for m in models}
    for m in L.models:
        if m.mtype != "GWF6" or m.name.upper() not in names:
            continue
        lines = _lines(ws / m.nam)
        opt = [b for b in _blocks(lines) if b[0] == "OPTIONS"]
        if opt:
            lines.insert(opt[0][3], "  NEWTON  UNDER_RELAXATION")
        else:
            lines = ["BEGIN options", "  NEWTON  UNDER_RELAXATION", "END options", ""] + lines
        _rewrite(ws / m.nam, lines)
    done = []
    for typ, f, mnames in L.solutions:
        if typ != "IMS6" or not names & {x.upper() for x in mnames}:
            continue
        lines, _ = tighten_ims(_lines(ws / f), 1.0, None, None)    # the present criteria, written out
        lines, has_ur, has_bt = _ims_newton(lines)
        _rewrite(ws / f, lines)
        done.append(f"{f}: BICGSTAB" + ("" if has_ur else ", DBD under-relaxation") + ("" if has_bt else
                                                                                        ", backtracking"))
    return ("NEWTON UNDER_RELAXATION in " + ", ".join(repr(m) for m in models) + ", nothing else changed in the model"
            + ("; " + "; ".join(done) if done else ""))


def budget_rate(lst: Path) -> float | None:
    """Largest TOTAL IN rate of the last budget tables of a model listing (None: no budget printed)."""
    try:
        with open(lst, "rb") as f:
            f.seek(0, 2)
            f.seek(max(0, f.tell() - 400_000))
            tail = f.read().decode(errors="replace")
    except OSError:
        return None
    vals = [_num(x) for x in re.findall(r"TOTAL IN =\s*\S+\s+TOTAL IN =\s*(\S+)", tail)]
    vals = [v for v in vals if v is not None and math.isfinite(v) and v > 0]
    return max(vals) if vals else None


# ================================================================================================
# copies and runs
# ================================================================================================
def find_exe(exe: str | None = None, develop: bool = False) -> str:
    """The MF6 to run: --exe, else (develop: a CHF / OLF / SWF model, which the release refuses) $MF6_DEVELOP or
    /opt/agentflopy/envs/mf6-develop/mf6 as the chf / olf skills use, else $MF6_EXE, <repo>/.bin/mf6, mf6 next to
    python, mf6 on PATH."""
    dev = (os.environ.get("MF6_DEVELOP", str(Path("/opt/agentflopy/envs/mf6-develop/mf6"))),) if develop else ()
    for c in (exe, *dev, os.environ.get("MF6_EXE"), REPO / ".bin" / "mf6", Path(sys.executable).parent / "mf6"):
        if c and Path(c).is_file():
            return str(Path(c).resolve())
    return shutil.which(str(exe or "mf6")) or str(exe or "mf6")


def copy_inputs(L: Layout, src: Path, dst: Path, link: bool = False):
    """Copy the input files (and make the output folders) of the simulation src into dst. link: files above
    16 MB are hard-linked (only between two scratch copies, never to the solver's files)."""
    for f, size in L.inputs.items():
        d = dst / f
        d.parent.mkdir(parents=True, exist_ok=True)
        if d.exists():
            continue
        if link and size > (16 << 20):
            try:
                os.link(src / f, d)
                continue
            except OSError:
                pass
        shutil.copyfile(src / f, d)
    for o in L.outdirs:
        (dst / o).mkdir(parents=True, exist_ok=True)


def _continue(ws: Path):
    """Add CONTINUE to the mfsim.nam of a scratch copy: a time step that does not converge must not stop the run."""
    nam = _lines(ws / "mfsim.nam")
    opt = [b for b in _blocks(nam) if b[0] == "OPTIONS"]
    if opt and not any((_tok(l) or [""])[0].upper() == "CONTINUE" for l in nam[opt[0][2]:opt[0][3]]):
        nam.insert(opt[0][3], "  CONTINUE")
    elif not opt:
        nam = ["BEGIN options", "  CONTINUE", "END options", ""] + nam
    _rewrite(ws / "mfsim.nam", nam)


def _rewrite(path: Path, lines: list[str]):
    """Replace a file of a scratch copy (never write through a hard link)."""
    path.unlink(missing_ok=True)
    path.write_text("\n".join(lines) + "\n")


def prev_seconds(sim: Path) -> float | None:
    """Run time MF6 printed at the end of the solver's own mfsim.lst (None if not found)."""
    try:
        with open(sim / "mfsim.lst", "rb") as f:
            f.seek(0, 2)
            f.seek(max(0, f.tell() - 3000))
            tail = f.read().decode(errors="replace")
    except OSError:
        return None
    m = re.search(r"Elapsed run time:(.*)", tail)
    if not m:
        return None
    sec = 0.0
    for val, unit in re.findall(r"([\d.]+)\s+(Days?|Hours?|Minutes?|Seconds?)", m.group(1)):
        sec += float(val) * {"d": 86400.0, "h": 3600.0, "m": 60.0, "s": 1.0}[unit[0].lower()]
    return sec


def run_mf6(ws: Path, exe: str, timeout: float) -> dict:
    """One MF6 run in ws: {"ok", "seconds", "timed_out", "why"} (ok: 'Normal termination' in the new mfsim.lst)."""
    t0 = time.time()
    r = {"ok": False, "seconds": 0.0, "timed_out": False, "why": "", "unconverged": 0}
    log = ws / "converge_mf6.out"
    try:
        with open(log, "w") as fo:
            subprocess.run([exe], cwd=str(ws), stdout=fo, stderr=subprocess.STDOUT, timeout=max(timeout, 1.0))
    except subprocess.TimeoutExpired:
        r["timed_out"] = True
    except OSError as e:
        r["why"] = f"cannot run {exe}: {e}"
    r["seconds"] = time.time() - t0
    if r["timed_out"] or r["why"]:
        return r
    try:
        txt = (ws / "mfsim.lst").read_text(errors="replace")
    except OSError:
        txt = ""
    r["unconverged"] = len(re.findall(r"^ *Solution Group +\d+ did not converge", txt, re.M))
    if NORMAL in txt[-6000:]:
        r["ok"] = True
        return r
    m = re.search(r"ERROR REPORT:\s*\n\s*\n?\s*1\.\s*((?:.+\n?){1,3})", txt)
    why = " ".join(m.group(1).split()) if m else ""
    if not why:                                              # a crash: the last lines MF6 printed
        tail = [x.strip() for x in _lines(log)[-12:] if x.strip()]
        crash = [x for x in tail if re.search(r"error|overflow|fault|killed|abort", x, re.I)]
        why = "MF6 stopped: " + " ".join((crash or tail)[-2:])
    r["why"] = why[:240] or "MF6 did not end with 'Normal termination'"
    return r


# ================================================================================================
# comparison
# ================================================================================================
def _records(hf) -> list[tuple]:
    """[(kper, kstp, totim)] (1-based, as in the file) of the distinct times of a flopy HeadFile, in file order."""
    ra = hf.recordarray
    out, seen = [], set()
    for kstp, kper, totim in zip(ra["kstp"].tolist(), ra["kper"].tolist(), ra["totim"].tolist()):
        if (kper, kstp) not in seen:
            seen.add((kper, kstp))
            out.append((kper, kstp, totim))
    return out


def _open(path: Path, var: str):
    import flopy
    if not path.is_file() or path.stat().st_size == 0:
        return None
    try:
        return flopy.utils.HeadFile(str(path), text=var.lower(), precision="double")
    except Exception:                                     # noqa: BLE001  (an unreadable file gives no verdict)
        return None


def _pick(pairs: list, nmax: int) -> list:
    """At most nmax (base record, variant record) pairs: the last one of every period, the rest evenly spaced."""
    if len(pairs) <= nmax:
        return pairs
    ends = {i for i, p in enumerate(pairs) if i + 1 == len(pairs) or pairs[i + 1][0][0] != p[0][0]}
    if len(ends) > nmax:
        ends = set(sorted(ends)[-nmax:])
    rest = [i for i in range(len(pairs)) if i not in ends]
    n = max(nmax - len(ends), 0)
    keep = ends | {rest[int(j)] for j in np.linspace(0, len(rest) - 1, n)} if n and rest else ends
    return [pairs[i] for i in sorted(keep)]


def _cell(idx: tuple, grid: str, pkg: str) -> str:
    k, i, j = (int(x) + 1 for x in idx)
    if pkg:
        return f"{pkg} feature {j}"
    if grid == "DIS6":
        return f"cell ({k}, {i}, {j})"
    if grid == "DISV6":
        return f"cell (layer {k}, cell2d {j})"
    return f"node {j}" if (k, i) == (1, 1) else f"cell ({k}, {i}, {j})"


class _AtLimit(Exception):
    """The closure criteria cannot be tightened (already at the limit of the arithmetic)."""


class _Worst:
    """Largest relative change, for each floor and each scope: "all" (every saved time) and "ends" (the last saved
    step of every stress period); in both, the first EARLY time steps after the start of the first transient period
    are left out unless the run ends there."""

    def __init__(self, floors):
        self.floors = tuple(floors)
        self.best = {s: {f: None for f in self.floors} for s in SCOPES}

    def offer(self, scope: str, f: float, rel: float, make):
        b = self.best[scope][f]
        if b is None or rel > b["rel"]:
            self.best[scope][f] = {"rel": float(rel), **make()}

    def result(self) -> dict:
        return {s: {f"{f:g}": v for f, v in d.items() if v is not None} for s, d in self.best.items()}


def compare_dv(fb: Path, fv: Path, var: str, step_map, floors, last_only: bool, grid: str, pkg: str,
               fref: Path | None = None, series: bool = False, since=None, cells=None,
               fallback: tuple | None = None) -> dict | None:
    """Compare one dependent-variable file of the baseline (fb) with the variant's (fv).
    step_map((kper, kstp)) -> the variant's (kper, kstp) of the same time; last_only: final state against final
    state (extend); fref: the same file of the reference run (the state at the start of the first transient
    period; without it the first saved time of the baseline is the reference). Scope "ends" = the last saved step
    of every stress period; since(kper, kstp) -> time steps since the start of the first transient period (the
    first EARLY of them are not judged, unless they are the last compared time); cells: judge these cells only
    (1-based (layer, row, column), (layer, cell2d) or (node,)); fallback: (largest change, range) of the model's
    heads, the scale of an advanced-package file that has none of its own (one MAW well in a steady run).
    None: nothing can be compared."""
    hb, hv = _open(fb, var), _open(fv, var)
    if hb is None or hv is None:
        return None
    rb, rv = _records(hb), _records(hv)
    if not rb or not rv:
        return None
    have = {(p, s) for p, s, _ in rv}
    last_saved = {p: s for p, s, _ in rb}                    # period -> its last saved step (baseline)
    if last_only:
        pairs = [(rb[-1], rv[-1])]
    else:
        pairs = [(r, step_map((r[0], r[1]))) for r in rb]
        pairs = _pick([(r, v) for r, v in pairs if v in have], MAX_TIMES)
    if not pairs:
        return None

    def get(h, kper, kstp):
        return np.asarray(h.get_data(kstpkper=(kstp - 1, kper - 1)), float)

    x0, ref = get(hb, rb[0][0], rb[0][1]), "first"
    hr = _open(fref, var) if fref is not None else None
    if hr is not None:
        rr = _records(hr)
        xr = get(hr, rr[-1][0], rr[-1][1]) if rr else None
        if xr is not None and xr.shape == x0.shape:
            x0, ref = xr, "start"
    ok0 = np.isfinite(x0) & (np.abs(x0) < 1e29)
    only = None
    if cells:
        only = np.zeros(x0.shape, bool)
        for c in cells:
            idx = (c[0] - 1, c[1] - 1, c[2] - 1) if len(c) == 3 else (c[0] - 1, 0, c[1] - 1) if len(c) == 2 \
                else (0, 0, c[0] - 1)
            if all(0 <= i < n for i, n in zip(idx, x0.shape)):
                only[idx] = True
        if not only.any():
            return None
    # scale: the baseline's range and its largest change since the reference state
    scale_recs = _pick([(r, None) for r in rb], MAX_TIMES) if last_only else pairs
    lo, hi, chg, vmax, cache = math.inf, -math.inf, 0.0, 0.0, {}
    small = x0.size * len(scale_recs) <= 4e7
    for r, _ in scale_recs:
        b = get(hb, r[0], r[1])
        if small:
            cache[(r[0], r[1])] = b
        ok = np.isfinite(b) & (np.abs(b) < 1e29)
        if ok.any():
            lo, hi = min(lo, float(b[ok].min())), max(hi, float(b[ok].max()))
            vmax = max(vmax, float(np.abs(b[ok]).max()))
            both = ok & ok0
            if both.any():
                chg = max(chg, float(np.abs(b[both] - x0[both]).max()))
    if not math.isfinite(lo):
        return None
    rng = hi - lo
    constant = max(chg, rng) <= FLAT * vmax                  # one value everywhere and always: nothing to scale by
    transient = chg > 0 and chg >= SIGNAL * rng
    if fallback and (constant or (not transient and rng <= 0)) and fallback[1] > 0:
        constant, transient, rng = False, False, fallback[1]   # judged against the model's head range
    chg_s = chg
    W = _Worst(floors)
    absmax, dry, ser = None, 0, []
    for r, v in pairs:
        early = since is not None and 0 < since(r[0], r[1]) <= EARLY and r is not pairs[-1][0]
        b = cache.get((r[0], r[1]))
        if b is None:
            b = get(hb, r[0], r[1])
        x = get(hv, v[0], v[1])
        if x.shape != b.shape:
            return None
        okb = np.isfinite(b) & (np.abs(b) < 1e29)
        okx = np.isfinite(x) & (np.abs(x) < 1e29)
        dry = max(dry, int((okb != okx).sum()))
        ok = okb & okx if only is None else okb & okx & only
        if not ok.any():
            continue
        d = np.where(ok, np.abs(x - b), 0.0)
        loc = np.where(ok & ok0, np.abs(b - np.where(ok0, x0, 0.0)), 0.0)
        is_end = last_only or last_saved.get(r[0]) == r[1]
        scopes = () if early else SCOPES if is_end else SCOPES[:1]
        tnew = v[2] if last_only else r[2]

        def make(i, den, kind):
            idx = np.unravel_index(i, b.shape)
            return {"d": float(d[idx]), "scale": float(den), "kind": kind, "where": _cell(idx, grid, pkg),
                    "kper": r[0], "kstp": r[1], "time": float(r[2]), "base": float(b[idx]), "new": float(x[idx]),
                    "time_new": float(tnew)}
        i = int(np.argmax(d))
        if absmax is None or d.flat[i] > absmax["d"]:
            absmax = make(i, 0.0, "abs")
        rels = []
        for f in floors:
            if constant:
                break
            if transient:
                den = np.maximum(loc, f * chg_s)
                ratio = d / den
                i = int(np.argmax(ratio))
                kind = "local" if loc.flat[i] >= f * chg_s else "floor"
                rel, dn = float(ratio.flat[i]), float(den.flat[i])
            elif rng > 0:
                dn, kind = rng, "range"
                rel = float(d.flat[i]) / dn
            else:
                break
            rels.append(rel)
            for scope in scopes:
                W.offer(scope, f, rel, lambda i=i, dn=dn, kind=kind: make(i, dn, kind))
        if series and rels:
            ser.append([r[0], r[1], float(r[2]), int(is_end)] + [float(f"{x:.4g}") for x in rels])
    out = {"var": var.lower(), "n_times": len(pairs), "n_cells": int(x0.size), "change_max": chg_s, "range": rng,
           "value_max": vmax, "transient": bool(transient), "constant": bool(constant), "ref": ref, "abs": absmax,
           "dry_mismatch": dry, "worst": W.result()}
    if series:
        out["series"] = ser                                  # [kper, kstp, time, period end?, rel per floor]
    return out


def _load_csv(path: Path):
    try:
        with open(path) as f:
            names = [x.strip().strip('"').upper() for x in f.readline().split(",")]
        a = np.genfromtxt(path, delimiter=",", skip_header=1, ndmin=2)
    except (OSError, ValueError):
        return None, None
    if a.ndim != 2 or a.shape[0] == 0 or a.shape[1] != len(names) or a.shape[1] < 2:
        return None, None
    return names, a


def compare_obs(fb: Path, fv: Path, types: dict, rowmap, ends: set, floors, last_only: bool,
                field_scale: dict, early: set | None = None, fref: Path | None = None,
                series: bool = False) -> dict | None:
    """Compare one OBS CSV. rowmap(base row) -> variant row (None: match by the time column); ends: base rows that
    end a stress period; early: base rows of the first EARLY steps of the transient (not judged unless the last
    row); field_scale: {TYPE: (largest
    change, range)} of the model's saved fields; fref: the same CSV of the reference run (its last row is the
    state at the start of the first transient period; without it the first row of the baseline is)."""
    nb, B = _load_csv(fb)
    nv, V = _load_csv(fv)
    if B is None or V is None or nb != nv:
        return None
    nr, Rf = _load_csv(fref) if fref is not None else (None, None)
    ref_row = Rf[-1, 1:] if Rf is not None and nr == nb else B[0, 1:]
    if last_only:
        rows = [(B.shape[0] - 1, V.shape[0] - 1)]
    else:
        rows = [(i, rowmap(i)) for i in range(B.shape[0])] if rowmap else []
        if not rows or any(j is None or j >= V.shape[0] for _, j in rows) or \
                not np.allclose(B[[i for i, _ in rows], 0], V[[j for _, j in rows], 0], rtol=1e-6, atol=0.0):
            j = np.searchsorted(V[:, 0], B[:, 0])              # by time: the nearest row, within 1e-9 of the time
            j = np.clip(j, 0, V.shape[0] - 1)
            j = np.where((j > 0) & (np.abs(V[np.maximum(j - 1, 0), 0] - B[:, 0]) < np.abs(V[j, 0] - B[:, 0])),
                         j - 1, j)
            good = np.abs(V[j, 0] - B[:, 0]) <= 1e-9 * np.maximum(np.abs(B[:, 0]), 1e-300)
            rows = [(i, int(j[i])) for i in range(B.shape[0]) if good[i]]
    if B.shape[0] != max(ends, default=-1) + 1 and rows:     # not one row per time step: only the last row is an end
        ends, early = {rows[-1][0]}, None
    if not rows:
        return None
    ib, iv = np.array([i for i, _ in rows]), np.array([j for _, j in rows])
    Bm, Vm = B[ib, 1:], V[iv, 1:]
    Ba = B[:, 1:]
    oka = np.isfinite(Ba) & (np.abs(Ba) < 1e29)
    ok = np.isfinite(Bm) & (np.abs(Bm) < 1e29) & np.isfinite(Vm) & (np.abs(Vm) < 1e29)
    d = np.where(ok, np.abs(Vm - Bm), 0.0)
    is_end = np.array([i in ends for i in ib]) | bool(last_only)
    judged = np.array([early is None or i not in early for i in ib])
    judged[-1] = True
    is_end = is_end & judged
    groups = {}
    for c, name in enumerate(nb[1:]):
        groups.setdefault(types.get(name, "?"), []).append(c)
    W = _Worst(floors)
    absmax = None
    row_rel = np.full((len(ib), len(floors)), -1.0)
    for typ, cols in groups.items():
        cols = np.array(cols)
        ba, okg = Ba[:, cols], oka[:, cols]
        if not okg.any():
            continue
        ok1 = np.isfinite(ref_row[cols]) & (np.abs(ref_row[cols]) < 1e29)
        first = np.where(ok1, ref_row[cols], 0.0)
        dep = typ in DEPVARS or typ == "?"
        if dep:
            chg = float(np.where(okg & ok1, np.abs(ba - first), 0.0).max())
            rng = float(ba[okg].max() - ba[okg].min())
            fc, fr = field_scale.get(typ, (0.0, 0.0))
            chg, rng = max(chg, fc), max(rng, fr)
            transient = chg > 0 and chg >= SIGNAL * rng
            if max(chg, rng) <= FLAT * float(np.abs(ba[okg]).max()):
                continue                                  # a constant: nothing to scale by
            loc = np.where(ok[:, cols] & ok1, np.abs(Bm[:, cols] - first), 0.0)
            top = chg
        else:                                             # DRAWDOWN and flows: the value itself is the signal
            top = float(np.abs(ba[okg]).max())
            transient, rng = True, 0.0
            loc = np.where(ok[:, cols], np.abs(Bm[:, cols]), 0.0)
        dg = d[:, cols]

        def make(r, c, den, kind):
            return {"d": float(dg[r, c]), "scale": float(den), "kind": kind, "where": f"OBS {nb[1 + cols[c]]}",
                    "obstype": typ, "row": int(ib[r]), "time": float(B[ib[r], 0]), "base": float(Bm[r, cols[c]]),
                    "new": float(Vm[r, cols[c]]), "time_new": float(V[iv[r], 0])}
        r, c = np.unravel_index(int(np.argmax(dg)), dg.shape)
        if absmax is None or dg[r, c] > absmax["d"]:
            absmax = make(r, c, 0.0, "abs")
        if (transient and top <= 0) or (not transient and rng <= 0):
            continue                                      # no scale: a single steady value (absolute change only)
        for kf, f in enumerate(floors):
            den = np.maximum(loc, f * top) if transient else np.full(dg.shape, rng)
            ratio = dg / den
            row_rel[:, kf] = np.maximum(row_rel[:, kf], ratio.max(axis=1))
            for scope, sel in (("all", judged), ("ends", is_end)):
                if not sel.any():
                    continue
                rr = np.where(sel[:, None], ratio, -1.0)
                r, c = np.unravel_index(int(np.argmax(rr)), rr.shape)
                kind = ("range" if not transient else "local" if loc[r, c] >= f * top else "floor")
                W.offer(scope, f, float(rr[r, c]), lambda r=r, c=c, kind=kind: make(r, c, den[r, c], kind))
    out = {"var": "obs", "n_times": len(rows), "n_cols": int(Bm.shape[1]), "abs": absmax,
           "ref": "start" if Rf is not None and nr == nb else "first", "worst": W.result()}
    if series:                                               # [row, time, period end?, rel per floor], <= ~300 rows
        keep = sorted(set(np.flatnonzero(is_end).tolist())
                      | set(np.linspace(0, len(ib) - 1, min(len(ib), MAX_TIMES)).astype(int).tolist()))
        out["series"] = [[int(ib[k]), float(B[ib[k], 0]), int(is_end[k])] + [float(f"{x:.4g}") for x in row_rel[k]]
                         for k in keep if row_rel[k, 0] >= 0]
    return out


# ================================================================================================
# one simulation
# ================================================================================================
def _g(x: float, n: int = 4) -> str:
    return f"{x:.{n}g}"


def _pct(x: float) -> str:
    return f"{x:.2%}" if x >= 1e-3 or x == 0 else f"{100 * x:.1g}%"


def test_sim(sim, exe: str | None = None, extend: bool = False, budget_s: float = 300.0, jobs: int = 2,
             only: tuple | None = None, scratch=None, keep: bool = False, floors: tuple | None = None,
             factor: float = 100.0, series: bool = False, cells: list | None = None) -> dict:
    """Run the baseline and the variants of ONE simulation folder on copies and return the raw comparison:
    {"sim", "status" ("tested" | "skipped"), "why", "info", "seconds", "tdis", "base": {"seconds"},
     "variants": {"time" | "solver" | "extend": {"status": "done" | "skipped", "why", "seconds", "detail",
                  "items": [{"file", "var", "model", "abs", "worst": {"all" | "ends": {floor: {"rel", "d", "scale",
                  "kind", "where", "time", "base", "new", ...}}}}]}}}
    verdict(result) turns it into [FAIL] / [WARN] / [INFO] / [SKIP] lines. Nothing is written in sim."""
    sim = Path(sim).resolve()
    if floors is None:                                       # the floors verdict() uses
        floors = (FLOOR_CELL,) if cells else tuple(sorted({FLOOR, FLOOR_TRANSPORT}))
    t_start = time.time()
    deadline = t_start + budget_s
    want = [v for v in ORDER if (v != "extend" or extend) and (only is None or v in only)]
    R = {"sim": str(sim), "status": "skipped", "why": "", "info": [], "seconds": 0.0, "variants": {},
         "base": {}, "floors": [f"{f:g}" for f in floors], "cells": [list(c) for c in cells or []]}

    def skip(why: str) -> dict:
        R["why"] = why
        R["seconds"] = round(time.time() - t_start, 2)
        return R

    if not (sim / "mfsim.nam").is_file():
        return skip("no mfsim.nam")
    L = read_layout(sim)
    if L.problems:
        return skip(L.problems[0])
    td = read_tdis(sim, L.tdis) if L.tdis else None
    if td is None:
        return skip("the TDIS file could not be read")
    kinds = ", ".join(f"{m.mtype[:-1].lower()} {m.name}" for m in L.models)
    R["models"] = [[m.mtype, m.name] for m in L.models]
    if not L.dv and not L.obs:
        return skip(f"no saved dependent variable (OC HEAD / CONCENTRATION / TEMPERATURE FILEOUT) and no OBS "
                    f"output to compare ({kinds or 'no model'})")
    if sum(L.inputs.values()) > BIG_COPY:
        return skip(f"the input files are {sum(L.inputs.values()) / 2 ** 30:.1f} GB: not copied")
    trans = transient_periods(L, td.nper)
    R["tdis"] = {"nper": td.nper, "steps": td.total_steps(), "transient_periods": int(sum(trans)),
                 "ats": td.ats, "units": td.units}
    if series:
        R["tdis"].update(nstp=[r[1] for r in td.rows], transient=[int(t) for t in trans],
                         perlen=[_num(r[0]) for r in td.rows], tsmult=[r[2] for r in td.rows])
    try:
        own = (sim / "mfsim.lst").read_text(errors="replace")[-6000:]
    except OSError:
        own = None
    if own is not None and NORMAL not in own:
        return skip("the run itself did not end with 'Normal termination' (see its mfsim.lst): fix and rerun it first")
    prev = prev_seconds(sim)
    R["base"]["previous_seconds"] = prev
    if prev is not None and prev > budget_s:
        return skip(f"the run itself took {prev:.0f} s, more than the time budget ({budget_s:.0f} s): raise "
                    "--budget-s to test it")
    exe = find_exe(exe, develop=any(m.mtype in ("CHF6", "OLF6", "SWF6") for m in L.models))
    R["exe"] = exe
    root = Path(tempfile.mkdtemp(prefix="converge_", dir=str(scratch) if scratch else None))
    R["scratch"] = str(root)
    try:
        def folder(tag: str) -> Path:
            return root.joinpath(tag, *NEST, sim.name or "sim")

        base = folder("base")
        copy_inputs(L, sim, base)

        def reference() -> tuple:
            """The state at the START of the first transient period, the zero of every change: a run of the steady
            periods before it, or (first period transient) of one step of 1e-6 of that period = the initial
            condition. Every dependent variable is saved at its end."""
            ws = folder("start")
            copy_inputs(L, base, ws, link=True)
            k = trans.index(True)
            write_tdis(td, td.rows[:k] if k else [[repr(_num(td.rows[0][0]) * 1e-6), 1, 1.0]], ws / L.tdis)
            _continue(ws)
            for oc in L.oc:
                lines = _lines(ws / oc)
                first = min((b[2] for b in _blocks(lines) if b[0] == "PERIOD"), default=len(lines))
                save = [f"  SAVE  {o['var']}  LAST" for o in L.dv if o["src"] == oc and not o["pkg"]]
                _rewrite(ws / oc, lines[:first] + ["BEGIN period  1", *save, "END period  1"])
            return ws, run_mf6(ws, exe, max(min(deadline - time.time(), 120.0), 5.0))

        ref_ws, pool0, fut = None, None, None
        if any(trans) and jobs > 1:                             # alongside the baseline
            pool0 = ThreadPoolExecutor(max_workers=1)
            fut = pool0.submit(reference)
        rb = run_mf6(base, exe, deadline - time.time())
        if any(trans):
            try:
                ref_ws, r0 = fut.result() if fut is not None else reference()
            except Exception as e:                            # noqa: BLE001
                ref_ws, r0 = None, {"ok": False, "why": f"{type(e).__name__}: {e}", "seconds": 0.0}
            if pool0 is not None:
                pool0.shutdown()
            R["base"]["reference_seconds"] = round(r0["seconds"], 2)
            if not r0["ok"]:
                ref_ws = None
                R["info"].append("the state at the start of the transient period could not be computed "
                                 f"({r0['why'][:120] or 'time'}): changes are measured from the first saved time")
        R["base"]["seconds"] = round(rb["seconds"], 2)
        R["base"]["unconverged"] = rb["unconverged"]
        if not rb["ok"]:
            miss = f" (missing input: {', '.join(L.missing[:3])})" if L.missing else ""
            return skip(("the baseline rerun did not finish within the time budget "
                         f"({budget_s:.0f} s)") if rb["timed_out"] else
                        f"a plain MF6 rerun of a copy of the input files does not end normally ({exe}): "
                        f"{rb['why']}{miss}"
                        + (" (pass --exe with the MF6 build that made the run)" if "development" in rb["why"] else
                           " (a run driven through the MF6 API, or by files that have changed since, cannot be "
                           "tested this way)"))
        tb = max(rb["seconds"], 0.05)
        # --------------------------------------------------------------------------- the variants
        fac = [2 if t else 1 for t in trans]
        plans, quiet = {}, set()
        for v in want:
            if v == "time":
                if td.ats:
                    plans[v] = "ATS (adaptive time stepping) is active: MF6 chooses the steps itself"
                elif not any(trans):
                    plans[v] = "no transient stress period (nothing to refine)"
            elif v == "extend":
                if not trans[-1]:
                    plans[v] = "the last stress period is steady state: its result does not depend on its length"
            elif v == "solver":
                if not any(s[0] == "IMS6" for s in L.solutions):
                    plans[v] = "no IMS solution"
            elif v == "newton":                               # triggered only: read from the baseline's output
                try:
                    if str(Path(__file__).resolve().parent) not in sys.path:
                        sys.path.insert(0, str(Path(__file__).resolve().parent))
                    import newton_check
                    trig = newton_check.newton_triggers(base)
                    R["newton"] = {k: trig[k] for k in ("triggered", "text", "models", "newton", "why")}
                    if not trig["triggered"]:
                        plans[v] = trig["why"]
                        quiet.add(v)
                except Exception as e:                        # noqa: BLE001  (unreadable input: no verdict)
                    plans[v] = f"the triggers could not be read ({type(e).__name__}: {e})"
        # expected run times: by the number of time steps (5 / 10 % margin); the solver variant from experience
        nbase = max(td.total_steps(), 1)
        last = td.rows[-1]
        n_ext = min(max(int(math.ceil(_num(last[0]) / dt_max(_num(last[0]), last[1], last[2]) - 1e-9)), 1), last[1])
        cost = {"time": 1.05 * sum(r[1] * f for r, f in zip(td.rows, fac)) / nbase,
                "extend": 1.1 * (nbase + n_ext) / nbase, "solver": SOLVER_COST, "newton": NEWTON_COST}
        # schedule in --jobs lanes by expected run time
        lanes = [[] for _ in range(max(1, jobs))]
        load = [0.0] * len(lanes)
        left = deadline - time.time()
        for v in want:
            if v in plans:
                continue
            est = cost[v] * tb
            k = int(np.argmin(load))
            if load[k] + est > left:
                plans[v] = (f"its expected run time ({est:.0f} s = {cost[v]:.2g} x the baseline's {tb:.1f} s) does not "
                            f"fit in what is left of the time budget ({max(left - load[k], 0):.0f} of "
                            f"{budget_s:.0f} s): raise --budget-s")
                continue
            load[k] += est
            lanes[k].append(v)

        vmax = {}                                            # model -> largest |value| (floor of the closure)
        for o in L.dv:
            if not o["pkg"]:
                h = _open(base / o["file"], o["var"])
                if h is not None:
                    try:
                        a = np.asarray(h.get_data(idx=len(h.recordarray) - 1), float)
                        a = a[np.isfinite(a) & (np.abs(a) < 1e29)]
                        if a.size:
                            vmax[o["model"]] = float(np.abs(a).max())
                    except Exception:                         # noqa: BLE001
                        pass
                    h.close()

        qtot = {}                                            # model -> largest budget rate (floor of RCLOSE)
        for m in L.models:
            q = budget_rate(base / (m.lst or f"{m.name}.lst"))
            if q:
                qtot[m.name] = q

        def build(v: str) -> tuple[Path, str]:
            ws = folder(v)
            copy_inputs(L, base, ws, link=True)
            if v == "time":
                rows = [[r[0], r[1] * f, math.sqrt(r[2]) if f == 2 else r[2]] for r, f in zip(td.rows, fac)]
                write_tdis(td, rows, ws / L.tdis)
                for oc in L.oc:
                    new = refine_oc(_lines(ws / oc), td.nper, fac)
                    if new is not None:
                        _rewrite(ws / oc, new)
                a = max(dt_max(_num(r[0]), r[1], r[2]) for r, f in zip(td.rows, fac) if f == 2)
                b = max(dt_max(_num(r[0]), r[1], r[2]) for r, f in zip(rows, fac) if f == 2)
                n = sum(f == 2 for f in fac)
                return ws, (f"{n} transient stress period{'s' if n > 1 else ''}, {td.total_steps()} -> "
                            f"{sum(r[1] for r in rows)} steps, largest step {_g(a)} -> {_g(b)}"
                            f"{' ' + td.units if td.units else ''}")
            if v == "newton":
                return ws, newtonize(ws, L, R["newton"]["models"])
            if v == "extend":
                # one more period of the same length and stresses, in equal steps no longer than the largest step
                # of the last period (a geometric series must not start again from its first, tiny step)
                n = n_ext
                write_tdis(td, td.rows + [[last[0], n, 1.0]], ws / L.tdis)
                tot = sum(_num(r[0]) for r in td.rows)
                return ws, (f"total time {_g(tot)} -> {_g(tot + _num(last[0]))}"
                            f"{' ' + td.units if td.units else ''}, {n} more step{'s' if n > 1 else ''}")
            _continue(ws)                                     # a step that cannot meet the tighter criteria
            txt, now, changed = [], [], False
            for typ, f, names in L.solutions:
                if typ != "IMS6":
                    continue
                vm = max([vmax[n] for n in names if n in vmax], default=None)
                qt = min([qtot[n] for n in names if n in qtot], default=None)
                new, chg = tighten_ims(_lines(ws / f), factor, vm, qt)
                _rewrite(ws / f, new)
                tight = [f"{k} {_g(a)} -> {_g(b)}" for k, (a, b) in chg.items() if "CLOSE" in k and b < a]
                changed |= bool(tight)
                now.append(", ".join(f"{k} {_g(a)}" for k, (a, b) in chg.items() if "CLOSE" in k))
                if tight:
                    txt.append(f"{f}: " + ", ".join(tight))
            if not changed:
                raise _AtLimit("; ".join(list(dict.fromkeys(now))[:2]))
            txt = list(dict.fromkeys(txt))
            return ws, "; ".join(txt[:2]) + (f"; and {len(txt) - 2} more IMS files" if len(txt) > 2 else "")

        runs = {}

        def lane(vs: list):
            for v in vs:
                t_left = deadline - time.time()
                if t_left < 1.0:
                    runs[v] = (None, "", {"ok": False, "seconds": 0.0, "timed_out": True, "why": ""})
                    continue
                try:
                    ws, detail = build(v)
                except _AtLimit as e:
                    runs[v] = (None, str(e), {"ok": False, "seconds": 0.0, "timed_out": False, "at_limit": True,
                                              "why": ""})
                    continue
                except Exception as e:                        # noqa: BLE001
                    runs[v] = (None, "", {"ok": False, "seconds": 0.0, "timed_out": False,
                                          "why": f"the variant could not be written ({type(e).__name__}: {e})"})
                    continue
                cap = SLOW * cost[v] * tb + 10.0                 # a variant far slower than expected is stopped
                rr = run_mf6(ws, exe, min(t_left, cap))
                rr["capped"] = rr["timed_out"] and cap < t_left
                runs[v] = (ws, detail, rr)

        with ThreadPoolExecutor(max_workers=len(lanes)) as ex:
            list(ex.map(lane, [l for l in lanes]))

        # --------------------------------------------------------------------------- compare
        cum = list(np.cumsum([r[1] for r in td.rows]))
        ends = {int(c) - 1 for c in cum}
        before = int(sum(r[1] for r, t in zip(td.rows, trans[:trans.index(True)]))) if any(trans) else 0
        early = {before + k for k in range(EARLY)} if any(trans) else set()

        def since(kper: int, kstp: int) -> int:
            return (int(cum[kper - 2]) if kper > 1 else 0) + kstp - before if any(trans) else 10 ** 9
        grid = {m.name: getattr(m, "grid", "") for m in L.models}

        def row_fine(i: int):
            p = int(np.searchsorted(cum, i, side="right"))
            if p >= len(cum):
                return None
            k = i - (cum[p - 1] if p else 0) + 1             # step in period p + 1
            return sum(r[1] * f for r, f in zip(td.rows[:p], fac[:p])) + k * fac[p] - 1

        for v in want:
            V = {"status": "not_needed" if v in quiet else "skipped", "why": plans.get(v, ""), "seconds": 0.0,
                 "detail": "", "items": []}
            if v == "newton" and R.get("newton"):
                V["triggers"] = R["newton"]["text"]
            R["variants"][v] = V
            if v in plans:
                continue
            ws, V["detail"], rr = runs.get(v) or (None, "", {"ok": False, "seconds": 0.0, "timed_out": False,
                                                             "why": "the variant was not run"})
            V["seconds"] = round(rr["seconds"], 2)
            V["unconverged"] = rr.get("unconverged", 0)
            if rr.get("at_limit"):
                V["status"] = "at_limit"
                V["why"] = (f"the closure criteria are already at the limit of the arithmetic ({V['detail']}; "
                            "limits: DVCLOSE 1e-10 x the largest value, RCLOSE 1e-10 x the largest budget rate)")
                continue
            if not rr["ok"]:
                V["why"] = ((f"stopped after {rr['seconds']:.0f} s, {SLOW:g} x its expected run time (baseline "
                             f"{tb:.1f} s)" + (": the tighter closure criteria are probably out of reach (the present "
                                               "ones are already tight)" if v == "solver" else ""))
                            if rr.get("capped") else
                            (f"stopped after {rr['seconds']:.0f} s when the time budget ({budget_s:.0f} s) ended: "
                             "raise --budget-s") if rr["timed_out"] else
                            f"the variant run failed: {rr['why']}")
                V["failed"] = not rr["timed_out"]
                continue
            step_map = (lambda ks: (ks[0], ks[1] * fac[ks[0] - 1])) if v == "time" else (lambda ks: ks)
            last = v == "extend"
            scales = {}
            for o in sorted(L.dv, key=lambda o: bool(o["pkg"])):    # the models' own fields first (their scales)
                if cells and o["pkg"]:
                    continue                                  # --cell: the models' own fields only
                fb = scales.get(o["model"], {}).get("HEAD") if v == "newton" and o["pkg"] else None
                try:
                    c = compare_dv(base / o["file"], ws / o["file"], o["var"], step_map, floors, last,
                                   grid.get(o["model"], ""), o["pkg"], ref_ws / o["file"] if ref_ws else None,
                                   series, since, cells, fb)
                except Exception as e:                        # noqa: BLE001  (an unreadable file: no verdict)
                    R["info"].append(f"{o['file']} could not be compared ({type(e).__name__}: {e})")
                    c = None
                if c is None:
                    continue
                c.update(file=o["file"], model=o["model"], pkg=o["pkg"])
                V["items"].append(c)
                if not o["pkg"]:
                    scales.setdefault(o["model"], {})[o["var"]] = (c["change_max"], c["range"])
            for o in ([] if cells else L.obs):
                try:
                    c = compare_obs(base / o["file"], ws / o["file"], o["types"],
                                    row_fine if v == "time" else (lambda i: i), ends, floors, last,
                                    scales.get(o["model"], {}), early, ref_ws / o["file"] if ref_ws else None,
                                    series)
                except Exception as e:                        # noqa: BLE001
                    R["info"].append(f"{o['file']} could not be compared ({type(e).__name__}: {e})")
                    c = None
                if c is None:
                    continue
                c.update(file=o["file"], model=o["model"], pkg="")
                V["items"].append(c)
            if not V["items"]:
                V["why"] = "no saved output could be compared (the output files are empty or share no saved time)"
                continue
            V["status"] = "done"
        R["status"] = "tested"
    finally:
        if not keep:
            shutil.rmtree(root, ignore_errors=True)
            R.pop("scratch", None)
    R["seconds"] = round(time.time() - t_start, 2)
    return R


# ================================================================================================
# verdict
# ================================================================================================
NAMES = {"time": "time steps", "solver": "solver closure", "extend": "longer run", "newton": "formulation"}
WHAT = {"time": "twice the time steps", "solver": "a 100 x tighter solver closure",
        "extend": "running the last stress period twice as long",
        "newton": "the Newton formulation"}
CHOOSE = ("The answer depends on the GWF formulation. Choose it for a physical reason tied to the request and state "
          "the choice and the reason in your answer: does the water table cross a layer boundary, so that cells "
          "dewater that must keep conducting (Newton keeps them in the solution), or must dried cells drop out of "
          "the flow system (standard formulation; then check that it does not depend on the starting head)? For "
          "a multi-aquifer well in a partly saturated cell MF6 documents the cell's saturation for the well "
          "conductance, which only its Newton branch uses (the standard one averages cell and well-bore heads). "
          "Do not choose a starting head to make the answer stable")
FIX = {
    "time": "refine the time steps (more steps, a multiplier nearer 1), rerun and recompute your answer",
    "solver": "tighten the IMS closure criteria (OUTER_DVCLOSE, INNER_DVCLOSE, INNER_RCLOSE; raise OUTER_MAXIMUM / "
              "INNER_MAXIMUM), rerun and recompute your answer",
    "extend": "if your answer is a steady-state value, run longer (or use a steady-state stress period) and "
              "recompute it",
}
MEANS = {
    "time": "the time-step error of the present run is about twice this change",
    "solver": "the present result is not converged to better than this change",
    "extend": "the final state is not a steady state: it is at least this far from it",
}


def item_floor(it: dict, cells: bool = False) -> float:
    """The floor that applies to an item: FLOOR_CELL when --cell names the cells to judge, FLOOR_TRANSPORT for the
    concentration / temperature fields, FLOOR for heads, stages and OBS columns."""
    if cells:
        return FLOOR_CELL
    return FLOOR_TRANSPORT if it["var"] in ("concentration", "temperature") else FLOOR


def variant_worst(V: dict, scope: str = SCOPE, floor: float | None = None, cells: bool = False) -> tuple:
    """(largest relative change, its record, the item) of one variant for a scope; (None, None, None) if no item has
    a scale. floor None: each item at its own floor (item_floor); else that floor for all (it must have been
    computed: test_sim(floors=...))."""
    best = (None, None, None)
    for it in V.get("items", []):
        f = item_floor(it, cells) if floor is None else floor
        w = it["worst"].get(scope, {}).get(f"{f:g}")
        if w is not None and (best[0] is None or w["rel"] > best[0]):
            best = (w["rel"], {**w, "floor": f}, it)
    return best


def _describe(w: dict, it: dict, units: str) -> str:
    """'<what> at t = .. by D (base -> new) = P % of SCALE (what the scale is)'."""
    var, u, floor = it["var"], (" " + units if units else ""), w.get("floor", FLOOR)
    share = "" if floor >= 1 else f"{floor:.0%} of "
    if var == "obs":
        typ = w.get("obstype", "?").lower()
        what = f"{w['where']} ({typ}, {it['file']})"
        dep = typ.upper() in DEPVARS or typ == "?"
        since = "the start of the transient run" if it.get("ref") == "start" else "the first time"
        kind = {"local": f"its change since {since}" if dep else "its size at that time",
                "floor": f"{share}the largest {'change' if dep else 'value'} of the {typ} observations",
                "range": f"the range of the {typ} values of the run"}[w["kind"]]
    else:
        what = (f"the {var} of {w['where']} (model {it['model']!r})" if it["pkg"] else
                f"the {var} of model {it['model']!r} at {w['where']}")
        since = "the start of the transient run" if it.get("ref") == "start" else "the first saved time"
        kind = {"local": ("the drawdown / head change" if var == "head" else f"the {var} change")
                + f" at that cell since {since}",
                "floor": f"{share}the largest {var} change of the run",
                "range": f"the {var} range of the run"}[w["kind"]]
    t = f"t = {_g(w['time'], 6)}{u}"
    if w.get("time_new", w["time"]) != w["time"]:
        t = f"the end of the run (t = {_g(w['time'], 6)} -> {_g(w['time_new'], 6)}{u})"
    return (f"{what} at {t} by {_g(w['d'])} ({_g(w['base'], 7)} -> {_g(w['new'], 7)}) = {_pct(w['rel'])} of "
            f"{_g(w['scale'])} ({kind})")


def item_limits(it: dict, w: dict | None = None, warn: float | None = None, fail: float | None = None,
                warn_other: float | None = None, fail_other: float | None = None) -> tuple[float, float]:
    """(WARN from, FAIL from) of an item: the head pair for heads and stages (an OBS file by the type of its worst
    column, w), the "other" pair for concentration / temperature fields and other OBS types. None: the defaults."""
    head = it["var"] in ("head", "stage") or (it["var"] == "obs" and (w or {}).get("obstype", "") in HEADLIKE)
    if head:
        return WARN_REL if warn is None else warn, FAIL_REL if fail is None else fail
    return WARN_OTHER if warn_other is None else warn_other, FAIL_OTHER if fail_other is None else fail_other


def variant_judged(V: dict, scope: str = SCOPE, cells: bool = False, floor: float | None = None, **limits) -> tuple:
    """(level 0 ok / 1 WARN / 2 FAIL, relative change, its record, the item, (warn, fail)) of the item of a variant
    that is worst against its own thresholds; (None, ...) when no item has a scale."""
    best = (None, None, None, None, None)
    for it in V.get("items", []):
        f = item_floor(it, cells) if floor is None else floor
        w = it["worst"].get(scope, {}).get(f"{f:g}")
        if w is None:
            continue
        wl, fl = item_limits(it, w, **limits)
        lev = 2 if w["rel"] >= fl else 1 if w["rel"] >= wl else 0
        if best[0] is None or (lev, w["rel"] / wl) > (best[0], best[1] / best[4][0]):
            best = (lev, w["rel"], {**w, "floor": f}, it, (wl, fl))
    return best


def verdict(R: dict, warn: float | None = None, fail: float | None = None, scope: str = SCOPE,
            floor: float | None = None, warn_other: float | None = None,
            fail_other: float | None = None) -> list[str]:
    """Tagged lines ([FAIL] / [WARN] / [INFO] / [SKIP]) of a test_sim result. None: the default thresholds
    (WARN_REL, FAIL_REL for heads and stages; WARN_OTHER, FAIL_OTHER for concentration and temperature fields and
    the other OBS types) and the floors of item_floor."""
    name = Path(R["sim"]).name
    if R["status"] != "tested":
        return [f"[SKIP] {name}: not tested: {R['why']}"]
    units = (R.get("tdis") or {}).get("units", "")
    cells = bool(R.get("cells"))
    lim = {"warn": warn, "fail": fail, "warn_other": warn_other, "fail_other": fail_other}
    out = []
    nb = R["base"].get("unconverged", 0)
    if nb:
        out.append(f"[WARN] {name}: {nb} time step(s) of the run itself did not converge (mfsim.nam CONTINUE lets MF6 "
                   "go on and end with 'Normal termination'): the results of those steps are not solutions; fix the "
                   "convergence (see mfsim.lst) before reading an answer")
    for v, V in R["variants"].items():
        head = f"{name}: {NAMES[v]}"
        if V["status"] == "not_needed":
            out.append(f"[INFO] {head}: not needed: {V['why']}")
            continue
        if V["status"] == "at_limit":
            out.append(f"[INFO] {head}: ok, not tested: {V['why']}")
            continue
        if V["status"] != "done":
            out.append(f"[SKIP] {head}: {V['why']}")
            continue
        lev, rel, w, it, limits = variant_judged(V, scope, cells, floor, **lim)
        nv = V.get("unconverged", 0)
        if lev is None:
            a = max((i["abs"] for i in V["items"] if i.get("abs")), key=lambda x: x["d"], default=None)
            out.append(f"[SKIP] {head}: nothing to scale the change by (the saved values are constant; largest "
                       f"change {_g(a['d']) if a else '?'} at {a['where'] if a else '?'})")
            continue
        wl, fl = limits
        if v == "solver" and nv > nb and lev:
            # the tighter criteria were out of reach in some steps (already near machine precision, or a model
            # that does not converge further): only a small change shows that the result is converged
            out.append(f"[SKIP] {head}: {nv} time step(s) could not meet the 100 x tighter criteria "
                       f"({V['detail']}) and the result differs by {_pct(rel)}: inconclusive (a nonlinear model "
                       "at its iteration limit?); look at the convergence in mfsim.lst")
            continue
        at = " (only the --cell cells are judged)" if cells else ""
        txt = f"{WHAT[v]} ({V['detail']}) change{'s' if v != 'time' else ''} {_describe(w, it, units)}{at}"
        if v == "newton":                                    # a modelling choice, not an error: WARN at most
            dry = max((i.get("dry_mismatch", 0) for i in V["items"]), default=0)
            more = f"; {dry} cell(s) dry in this run are active under Newton" if dry else ""
            if lev >= 1:
                out.append(f"[WARN] {head}: triggered by {V.get('triggers', '?')}. {txt[0].upper()}{txt[1:]}"
                           f"{more}. {CHOOSE}")
            else:
                out.append(f"[INFO] {head}: ok, triggered by {V.get('triggers', '?')}, but {txt}{more} (WARN from "
                           f"{100 * wl:g} %; {V['seconds']:.1f} s)")
            continue
        if lev == 2:
            out.append(f"[FAIL] {head}: {txt}: {MEANS[v]}; {FIX[v]}")
        elif lev == 1:
            hint = "" if cells or it["var"] == "obs" or v == "extend" else \
                "; --cell K,I,J judges only the cell your answer is read at"
            out.append(f"[WARN] {head}: {txt}: {MEANS[v]}; if your answer must be more accurate than that (a fitted "
                       f"parameter moves several times more than the head it is fitted to), {FIX[v]}{hint}")
        else:
            out.append(f"[INFO] {head}: ok, {txt} (WARN from {100 * wl:g} %, FAIL from {100 * fl:g} %; "
                       f"{V['seconds']:.1f} s)"
                       + (f"; {nv} step(s) could not meet the tighter criteria: the present ones are near the "
                          "limit of the arithmetic" if v == "solver" and nv > nb else ""))
        if scope == "ends" and v != "extend":
            lev2, rel2, w2, it2, _ = variant_judged(V, "all", cells, floor, **lim)
            if lev2 == 2 and lev < 2 and rel2 > 2 * rel:
                out.append(f"[INFO] {head}: inside a stress period the change is larger: {_describe(w2, it2, units)}"
                           "; it matters only if your answer is read at such a time (--times all judges every "
                           "saved time)")
        dry = max((i.get("dry_mismatch", 0) for i in V["items"]), default=0)
        if dry:
            out.append(f"[INFO] {head}: {dry} cell(s) are dry / inactive in one of the two runs only")
    return out


def level(lines: list[str]) -> str:
    return "FAIL" if any(l.startswith("[FAIL]") for l in lines) else \
        "WARN" if any(l.startswith("[WARN]") for l in lines) else "ok"


# ================================================================================================
# main
# ================================================================================================
def pick_sims(ws: Path, max_sims: int, all_sims: bool) -> tuple[list[Path], str]:
    """The simulations to test in a workspace, chosen as finish_gate.py chooses its answer sources."""
    if (ws / "mfsim.nam").is_file():
        return [ws], ""
    sys.path.insert(0, str(TOOLS))
    import finish_gate as FG                                  # same folder; imported here: no import cycle
    sims = FG.find_sims(ws)
    chosen, source = FG.choose_sims(ws, sims, max_sims)
    pick = chosen if all_sims else [s for s in chosen if s in source]
    note = (f"{len(sims)} simulations under {ws.name}: testing {len(pick)} "
            f"({'the most recently run' if all_sims else 'the answer sources, as finish_gate chooses them'})"
            if len(sims) > len(pick) else "")
    return pick, note


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ws", type=Path, help="a simulation folder (mfsim.nam) or a workspace holding several")
    ap.add_argument("--sim", type=Path, action="append", default=[], help="test this simulation folder (repeatable)")
    ap.add_argument("--extend", action="store_true", help="also run the last stress period twice as long")
    ap.add_argument("--budget-s", type=float, default=300.0, help="seconds for all runs of this call (default 300)")
    ap.add_argument("--jobs", type=int, default=2, help="variants run at a time (default 2)")
    ap.add_argument("--exe", help="MF6 executable (default: <repo>/.bin/mf6, else mf6 next to python / on PATH)")
    ap.add_argument("--warn", type=float, default=WARN_REL, help="heads and stages: WARN from this relative "
                    f"change (default {WARN_REL:g})")
    ap.add_argument("--fail", type=float, default=FAIL_REL, help=f"... FAIL from (default {FAIL_REL:g})")
    ap.add_argument("--warn-other", type=float, default=WARN_OTHER, help="concentration / temperature fields and "
                    f"OBS columns other than heads: WARN from (default {WARN_OTHER:g})")
    ap.add_argument("--fail-other", type=float, default=FAIL_OTHER, help=f"... FAIL from (default {FAIL_OTHER:g})")
    ap.add_argument("--times", choices=["ends", "all"], default=SCOPE,
                    help="judge the end of every stress period (default) or every saved time")
    ap.add_argument("--cell", action="append", default=[], metavar="K,I,J",
                    help="judge only this cell of the saved fields (repeatable; 1-based layer,row,column; DISV "
                         "layer,cell2d; DISU node): where your answer is read. OBS files are then not judged")
    ap.add_argument("--only", default="", help="comma list of time,newton,solver,extend (default: time,newton,solver; "
                    "newton runs only when triggered)")
    ap.add_argument("--max-sims", type=int, default=4)
    ap.add_argument("--all-sims", action="store_true", help="test all --max-sims candidates, not only the sources")
    ap.add_argument("--scratch", type=Path, help="make the scratch folder here (default: the system temp dir)")
    ap.add_argument("--keep", action="store_true", help="keep the scratch folder")
    ap.add_argument("--json", type=Path, help="write the raw numbers here")
    a = ap.parse_args(argv)

    ws = a.ws.resolve()
    t0 = time.time()
    if a.sim:
        sims, note = [(s if s.is_absolute() else (ws / s if (ws / s).is_dir() else s)).resolve() for s in a.sim], ""
    else:
        sims, note = pick_sims(ws, a.max_sims, a.all_sims)
    only = tuple(x.strip() for x in a.only.split(",") if x.strip()) or None
    if only and set(only) - set(ORDER):
        ap.error(f"--only takes {', '.join(ORDER)}")
    extend = a.extend or bool(only and "extend" in only)
    try:
        cells = [tuple(int(x) for x in re.split(r"[,\s]+", c.strip("() "))) for c in a.cell]
    except ValueError:
        ap.error("--cell takes 1-based integers: K,I,J (DISV: K,ICELL2D; DISU: NODE)")
    if any(len(c) not in (1, 2, 3) or min(c) < 1 for c in cells):
        ap.error("--cell takes 1-based integers: K,I,J (DISV: K,ICELL2D; DISU: NODE)")
    print(f"converge {ws}")
    if note:
        print(f"  {note}")
    if not sims:
        print("[SKIP] no simulation (mfsim.nam) found")
        print("converge: nothing tested -> PASS")
        return 0
    results, lines = [], []
    for k, sim in enumerate(sims):
        left = a.budget_s - (time.time() - t0)
        share = max(left, 0.0) / (len(sims) - k)
        if share < 2.0:
            R = {"sim": str(sim), "status": "skipped", "why": f"the time budget ({a.budget_s:.0f} s) is used up: "
                 "raise --budget-s", "variants": {}}
        else:
            R = test_sim(sim, exe=a.exe, extend=extend, budget_s=share, jobs=a.jobs, only=only, scratch=a.scratch,
                         keep=a.keep, cells=cells or None)
        results.append(R)
        if R["status"] == "tested":
            td = R["tdis"]
            print(f"  {Path(R['sim']).name}: {', '.join(m[0][:-1].lower() + ' ' + m[1] for m in R['models'])}; "
                  f"{td['nper']} stress period(s), {td['transient_periods']} transient, {td['steps']} steps; "
                  f"baseline rerun {R['base']['seconds']:.1f} s, test {R['seconds']:.1f} s"
                  + (f"; scratch kept: {R['scratch']}" if R.get("scratch") else ""))
        vl = verdict(R, a.warn, a.fail, a.times, None, a.warn_other, a.fail_other)
        R["lines"] = vl
        lines += vl
    for l in lines:
        print(l)
    n = {t: sum(l.startswith(f"[{t}]") for l in lines) for t in ("FAIL", "WARN", "INFO", "SKIP")}
    res = "FAIL" if n["FAIL"] else "FLAGGED" if n["WARN"] else "PASS"
    print(f"converge: {len(sims)} simulation(s): {n['FAIL']} FAIL, {n['WARN']} WARN, {n['INFO']} INFO, "
          f"{n['SKIP']} SKIP -> {res} ({time.time() - t0:.0f} s)"
          + (" -> refine as the FAIL lines say, rerun the model, recompute the answer" if n["FAIL"] else ""))
    if a.json:
        a.json.write_text(json.dumps({"ws": str(ws), "warn": a.warn, "fail": a.fail,
                                      "warn_other": a.warn_other, "fail_other": a.fail_other,
                                      "floors": {"head": FLOOR, "transport": FLOOR_TRANSPORT, "cell": FLOOR_CELL},
                                      "times": a.times, "results": results}, indent=1))
    return 1 if n["FAIL"] else 0


if __name__ == "__main__":
    sys.exit(main())
