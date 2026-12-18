"""Finish gate: run before answering. Checks every simulation in WS (check_all + audit_defaults), checks that
WS/answer.json exists, is valid JSON and holds a number (or null) for every requested key, checks the request's
numbers against the model (trace_request.py) and the answer sources' convergence and formulation (converge.py),
notes result-changing options (silent_notes.py), checks the physics of the results (physics.py), the placement
seen in the results (placement.py), the solver's statements (provenance.py, placement_statement.py) and the answers
against an independent estimate (estimator.py: one model call that sees only the request and the key names), and
prints a short verdict. Exit code 1 if anything FAILs (0 otherwise).

Usage:
  python skills_v2/tools/finish_gate.py WS [--keys K1 K2 ...] [--max-sims 4] [--jobs 4] [--timeout 600]
                                           [--transcript SESSION.jsonl] [--session-fails block|warn|off]
                                           [--request REQUEST.md] [--converge-budget-s 300] [--gate-budget-s 540]
                                           [--physics-fails block|warn] [--statements require|optional]
                                           [--estimator on|off|cache] [--estimator-model M] [--json OUT]
                                           [--no-checks]
  python skills_v2/tools/finish_gate.py --hook [--keys K1 K2 ...] [--max-blocks 2] [...]   (Claude Code Stop hook)

What it checks
  1. answer.json: WS/answer.json exists and parses as a JSON object; every --keys key is at the top level and is
     a finite number or null (true/false, strings, lists and nested objects are not numbers). Without --keys:
     at least one numeric value. Keys can also come from $FINISH_GATE_KEYS (space or comma separated) or from
     WS/.finish_gate_keys (one per line; for a call on a model folder, the nearest one up to 3 folders above WS,
     as WS/.request.md: a manual call on a model folder checks the request and keys the Stop hook checks).
  2. simulations (below WS, 3 levels; the --max-sims most recently run, those run before answer.json first): the
     ANSWER SOURCES, i.e. the last of them plus every one of another kind (other model / package types, e.g. the
     GWT and the PRT model that answer different keys; FMI gwf/ + prt/ pairs together), must end with "Normal
     termination" (an answer read from a crashed run is stale) and have no FAIL in check_all.py (default options,
     plus the --pass options the session last gave check_all for that folder) and audit_defaults.py. Copies of a
     kind already checked (sweeps, sensitivity runs) are side runs: their problems are listed as WARN. When the
     answers' provenance (answer_provenance.json, in WS or next to a simulation: the copy recording the most
     answer keys with readings of simulations under WS) names the simulations the answers were read from, those
     (with their gwf/ + prt/ and FMI flow partners) are the answer sources and every other run is a side run;
     provenance for only some keys adds to the rule above, and only simulations of a kind the provenance does not
     name (v2.7: a newer side run of the same kind is no longer taken as a source); no provenance: the rule above
     (v2.6.1). A key without an entry whose value equals a reading in the file's "readings" log names that
     reading's simulation (v2.7). A candidate that
     did not end normally (a closure test that failed to converge, a run killed at a time limit) is never the
     source when a run of the same kind ended normally: the most recent normal one is, the crashed one a side run
     (v2.6.3). check_all's PRT "no particle stopped at simulation end (istatus 10)" FAIL of an answer source
     (particles still moving when tracking stops: expected when the request sets the tracking time) blocks until
     answered under "check_all:prt-istatus10:<folder>" or until check_all gets --pass "prt:--allow-timeout" (the
     message says both; v2.6.3); every other check_all FAIL stays fix-only.
  3. session checks (--transcript, or the hook's transcript_path): every check the session ran (check_all.py
     with --pass, or a skills_v2/*/scripts/check_*.py, with the analytical options the agent chose, e.g.
     --pass "gwf:--theis ...") whose LAST run printed a [FAIL] is rerun now, with this toolkit's copy of the
     script, on the current model (a FAIL fixed since, or a false alarm of an older check version, clears).
     --session-fails warn (default) lists the FAILs still printed; block makes them block. The gate's own
     check_all takes the session's --allow-* flags (warn) or its full --pass options (block).
  4. request (WS/.request.md, written by the harness, or --request FILE; no file: not checked): trace_request.py
     traces every number of the request into the answer sources and the solver's scripts. A strong flag
     (UNCONVERTED, CONVERSION, SIGN: a unit or sign slip) is a FAIL until it is fixed or answered in WS/trace.json
     under the quantity as printed; NOT FOUND items are WARN (as frequent on right runs as on wrong ones). When an
     answer source was driven through the MF6 API (physics.api_run), an UNCONVERTED / CONVERSION flag of a number
     found only as a literal of the driver script is a WARN line: a rate set at run time is not in the input files
     (v2.6.3); a number found in a model input file keeps its flag.
  5. convergence: converge.py on the answer sources that ended normally: time steps halved, solver closure 100 x
     tighter and, only when its triggers fire (a convertible cell that dried, a MAW well in a partly saturated
     cell), the Newton formulation; not the --extend variant. All within --converge-budget-s (default 300 s; 0 =
     off). FAIL blocks. A WARN blocks until it is fixed or answered in WS/trace.json under the key the gate prints,
     "converge:<time|solver|newton|unconverged>:<simulation folder>": "the request prescribes these time steps" is
     a valid answer to a time-step WARN; the formulation WARN needs the chosen formulation (Newton or standard)
     and its physical reason. When the request prescribes the time steps (trace_request.prescribed_steps: "Use
     2-hour time steps in periods 2 and 3", "365 daily time steps", "120 time steps of 1 d"; not bounds such as
     "5 days or less") and the answer source uses exactly them (step length, number, periods, multiplier;
     steps_followed), the time-step WARN is an INFO line with the measured change, and a time-step FAIL a WARN
     answerable under its converge:time key (v2.6.1). The result is cached per simulation (folder, signature()
     and a hash of every input file) in WS/.finish_gate_cache.json: a repeated gate call on an unchanged model
     does not rerun it (a result cut short by the time budget only when that call has 1.5 x the time for it).
  6. silent options: up to 5 [INFO] lines of silent_notes.py on result-changing options in effect in the answer
     sources (official examples in which switching them changed the results without a message). Never blocking.
  7. physics (physics.py on the answer sources that ended normally): package balances per stress period, applied
     against specified rates, drawdown direction (and an answer.json *drawdown* key below 0), head / concentration
     / temperature bounds, plume direction, physical ranges after unit conversion. A FAIL blocks (fixed only); a
     WARN blocks until fixed or answered under "physics:<check>:<simulation folder>" (the answer.json part:
     "physics:drawdown:answer.json"). --physics-fails warn turns the FAILs of 7 and 8 into such blocking WARNs.
  8. placement from the results (placement.py, the same simulations): what the water entering a transport model
     carries (also through a boundary that is an inflow only under pumping: one flow rerun without the extraction
     wells), stream directions, lake connections, features in cells where they cannot act, a value given to two
     species. FAIL and WARN as 7, keys "placement-auto:<check>:<simulation folder>" (species: "...:species:ws").
     7 and 8 run in one worker process, physics of every simulation first, stopped at their share of the time
     (half of what is left, at most 300 s; placement's rerun gets 60 % of a simulation's share, at most 120 s);
     a check cut short is reported as not checked (never FAIL). Cached as 5 (signature, inputs hash, tool
     version) and also by the mfsim.lst of the run and of its FMI sources (the output they read).
  9. provenance (provenance.py): each answer key re-read from the MF6 output with WS/answer_provenance.json
     (answer.py records it; answer.note_provenance for values read by other code): a value the output no longer
     gives is a FAIL; a layer / point / time / unit that differs from the request (.request.md), or a computed
     value, is a WARN under "provenance:<aspect>:<key>". A re-read the tool cannot do or interpret (a file or
     folder gone, a record or field it does not read, a DATA-SPDIS reading whose components all differ from the
     answer: name the component in the reading's "part") is a WARN under "provenance:reread:<key>", not a FAIL
     (v2.6.2).
 10. placement statement (placement_statement.py on WS/placement.json, one entry per feature the request places):
     an unreadable file or feature is a FAIL; a cell, value, model or package that differs from the statement is
     a WARN under "placement:<aspect>:<feature name>". Entries of the template answer.write_answer writes (location
     and package empty) are unfilled: blocking under "statement:placement" until filled or answered (v2.7).
 12. species chains (v2.7, chain_check): two or more transport models among the answer sources whose SSM reads the
     same AUX column (same values) of the same flow package -> blocking item "chain:aux:<package>:<aux>" (every
     species gets the same source concentration); two or more answer-source simulations with flow + transport whose
     flow models differ in package types (sequential passes of a chain on different flow fields) -> blocking item
     "chain:gwf:<sim>|<sim>"; both answerable in trace.json (equal source values; flow scenarios the request names).
 11. independent estimate (v2.7; estimator.py): at the start of the gate, in a thread, one fresh `claude -p` call
     (model --estimator-model / $FINISH_GATE_ESTIMATOR_MODEL, default claude-sonnet-5-5; no tools, no files, no
     hooks, timeout min(120 s, the budget left)) gets only WS/.request.md and the answer key names and returns per
     key a rough estimate with its method and inputs, or null with a reason. Cached in WS/.finish_gate_estimates.json
     (a hash of the request, the keys, the model and the prompt version): a repeated call does not call again.
     answer.json outside x3 of it (estimate_check.compare; changes from "relative_to" for a level) -> WARN under
     "estimate:<key>", blocking until fixed or answered; a key without an estimate, or an estimate of no change
     (a x3 band around zero is empty), is a note; a call that fails (no network, a time-out, no claude executable,
     --estimator off) is one INFO line, never blocking. The --json report has "estimator" (source, model, cost,
     seconds, flagged keys). The solver no longer writes WS/estimate.json (v2.6.x); "estimate_order" stays in the
     report for a file that still exists. The statements are required (--statements require, the default): a key
     without provenance blocks under "provenance:missing:<key>"; no WS/placement.json under "statement:placement"
     (whether a request places features is not told reliably from its words, so the solver answers "the request
     places no features" when it places none). --statements optional: only the statements present are checked.
     9-11 run first (in a thread, at most 120 s), then 7-8, then 5. The statement files and trace.json are also accepted next to the answer's simulation (each
     answer-source folder and its parents up to WS; the lines say where they were found); of several copies that
     differ, the one nearest to an answer source is used (and the others named); trace.json lines of WS and of
     those folders all count (v2.6.1). A statement tool that fails (a toolkit bug) never blocks: its error is a
     [WARN] line ("... NOT CHECKED: <tool> failed (<error> at <file>:<line>)").
  WS/trace.json is the one explanation file of 4, 5 and 7-11: {"<key printed by a check>": "<one-line reason>"} (8
  characters or more; keys compared without case). Keys are stable across gate calls on an unchanged model. The
  blocking lines of 7-11 come after those of 1-6, FAILs first, then flagged items, then missing statements, at
  most 8 (the rest counted); --json OUT writes every blocking item and key.
  Measured on the same 798 development runs (scratch/gate_eval_v26b/SUMMARY.txt; method as below, the hook
  defaults, no trace.json): checks 7-8 block 20 of 693 right runs (2.9 %; 12 of them blocked by nothing else) and
  25 of 105 wrong runs, 12 of the 92 with an answer newly caught (CNC on the inflow cells x5, reversed SFR x2, a
  pumping-only inflow at the up-gradient value x2, a species mix-up, a MAW screen in another layer, an invented
  skin radius). The right-run blocks are real errors that did not move the graded answer (thermal conductivity in
  W/m/K x3, Manning's n per second x2, dry-cell losses x4, MAW radius / skin x2, central-scheme overshoots x2, a
  first-type C / T where the request gives the inflowing water's x4) or modelling devices (3). Under block the 5
  right-run FAILs need a fix (for 3 runs the only item a trace.json line cannot release), under warn one line each. The old runs have no
  statements, so 9-11 block all of them; inferred from the requests, an honest provenance would flag 3 wrong runs
  nothing else catches (MHT03 x2, MHT06: read one layer off) and 7 right ones. Checks 1-6 give the same reasons as
  before in 798 of 798 runs. Time per call: median 32 s, p90 255 s, max 815 s, none above 840 s (+3 s median, +13
  s p90 over the gate without 7-11); physics + placement median 2 s, max 134 s; a repeated call median 13 s with
  7-8 from the cache in every run. In the one run whose check_all used 800 of the 840 s, 7-8 were not checked and
  the convergence test was skipped (before: 39 s, which established only "steady state, not triggered").
  v2.6.1 (scratch/gate_eval_v261/SUMMARY.txt): the 111 Stop-hook calls of the v2.6 pilot replayed (snapshots,
  MF6 output regenerated, API runs redone with the solvers' scripts): 53 blocks -> 25; all 25 blocks on statement
  files written next to the model are gone, so are the rule-controlled wells (balance-applied) and the
  366-vs-365-day provenance item; no call gains a block (what the statement tools cannot check is INFO); the real
  catches stay (HPK03 drains and time steps, EFL03 STO audit, HHT04 Manning's n). On the 798 development runs
  (--statements optional) only check 5 changes: the time-step WARN of 16 right runs (13 blocked by nothing else)
  and 3 wrong runs (1) is an INFO line (prescribed steps used exactly), one wrong run's time-step FAIL a WARN to
  answer; the statement checks have no input on those runs (no statements, no provenance).
  v2.6.2 (scratch/gate_eval_v262/SUMMARY.txt): the 200 Stop-hook calls of the v2.6 pilot and its v2.6.1 rerun
  replayed with the v2.6.1 and the v2.6.2 gate on the same copies: 56 blocks -> 53, FAIL verdicts 59 -> 53, all
  from two changes: the DATA-SPDIS provenance FAILs of Sonnet and Haiku EFL03 (right answers; check 9 now reads
  the named field, a re-read it cannot interpret is a WARN) and the mass-balance FAIL of Haiku MTR02 (2192 stress
  periods: the GWT budget-table reader of check_reactive.py stopped at "STRESS PERIOD1000"). No other call changes
  a verdict or a blocking line; the estimate-order line (check 11) is "not determined" on all of them (readings
  recorded before v2.6.2). On the 798 development runs one right run is no longer blocked (haiku bare MTR02, 1096
  periods, the same mass-balance FAIL); nothing else changes.
  v2.6.3 (scratch/gate_eval_v263/SUMMARY.txt; bug fixes from the independent review of step 2b, no new check): the
  616 Stop-hook calls of the 399 v2.6.2 step-2b runs replayed with the v2.6.2 and the v2.6.3 gate: of the
  reviewer's 62 false positives 37 are gone and 7 (PRT istatus 10 where the request sets the tracking time) are
  answerable with a key; every one of the 17 real items stays (one is not reproducible offline); blocked calls 226
  -> 218 (most blocks are missing statements), sessions released after two blocks 12 -> 6. On the 798 development
  runs right runs blocked 99 -> 75 and wrong ones 59 -> 58 (that one's flag was itself false: a rate the API
  driver converts at run time); every changed reason belongs to one of the fixes.
  v2.7 (scratch/gate_eval_v27/SUMMARY.txt): the 616 hook calls of the 399 v2.6.2 step-2b runs replayed with the
  v2.6.3 and the v2.7 gate (estimator answers from the cache): blocked calls 218 -> 252 of 616, items 652
  -> 525 (the missing estimate.json statements, 162 lines, are gone; the estimator adds 46), first-call passes 189 ->
  173; every real item of the step-2b review is kept; median hook message of a block 4867 -> 2105 characters. On
  the 798 development runs (--statements optional) right runs blocked 76 -> 111, wrong 58 -> 75: the estimator 34
  right / 14 wrong newly blocked, npf-angle-xt3d 1 / 2, check_olf's ZDG slope 0 / 1. The estimator alone (band x3,
  one call per request, $0.023): 7 % of right runs and 36 % of wrong runs outside the band.
  v2.7 candidates ($AGENT_FLOPY_CANDIDATES "all" or a comma list; off by default, evaluated offline in
  scratch/gate_eval_v27 before any becomes the default): "ath2" (audit dsp-ath2 a FAIL), "cnc" (placement's
  first-type item a fix-only FAIL when the request says the entering water carries the value), "trace" (request
  tracer: an SI-only script literal without its model-unit value is CONVERSION). Offline (replay of the 616 step-2b
  hook calls and the 798 development runs) each blocked right runs (cnc 1, trace 23, ath2 18): not kept. Kept and
  on by default: the request tracer's UNIT flag (a flux per area times a cell width / area in RCH / EVT / UZF / PCP;
  fix only; 0 right runs, MTR01 Sonnet caught) and solver-setting literals left out of the matching (no change).
  Time: the whole gate keeps inside --gate-budget-s (default 840 s with --hook, under the hook timeout of 900 s;
  540 s otherwise, under the 600 s that a Bash tool call of the solver may last). Each check run of 2 and 3 is
  stopped when the budget is used up (at least 10 s each; reported as not checked, not FAIL), the convergence
  test gets min(--converge-budget-s, time left) and is skipped with an [INFO] when less than 20 s are left.
  The WARN lines of check_all and audit_defaults are listed (first few) but never block. On the bench3 runs (93 tasks each), blocking session FAILs
  stopped 12 of 85 correct opus_agent answers (warn: 0) for one more of 63 wrong haiku_agent answers caught
  (23 vs 22): mostly the agents' own analytical options (head bounds, Manning on non-wide channels). Use block
  for agents that ignore their own FAILs.
  Measured on the 798 development runs of benchmark 3 (scratch/gate_eval/SUMMARY.txt: copies with the request as
  .request.md and their MF6 output regenerated, two calls with the hook defaults, no trace.json, no transcript):
  checks 4-5 alone block 39 of 693 right runs (5.6 %): 34 by an unanswered convergence WARN (of the 32 time-step
  WARNs on right runs, 30 are in tasks whose request states the time steps: one line in trace.json releases them;
  formulation 9), 6 by a request flag (8 in all: 3 real slips that did not move the answer, 5 derived uses); no
  right run gets a convergence FAIL. On the 105 wrong runs they add 10 blocks to the 38 of checks 1-3 (request
  flags 4, the runs' unit slips; HPK01 x2 formulation; time steps / solver 4). Time per call: median 26 s, p90
  241 s, max 820 s, none above 840 s; a repeated call on an unchanged model: median 11 s (convergence cached).

Claude Code Stop hook (--hook)
  Reads the hook input JSON from stdin ({"session_id", "transcript_path", "cwd", "stop_hook_active", ...}); WS is
  "cwd" unless --ws is given. When stdin is a terminal, is empty, gives no data within HOOK_STDIN_S (5 s) or holds
  no session_id (the hook's command copied into a shell), the gate runs as a manual call (stdout, exit 1 on FAIL,
  the manual time budget), counts no block and prints one line saying to drop --hook (v2.6.1). On FAIL it prints
  the problems to stderr and exits 2, which blocks stopping and feeds the message back to the agent. The message
  is short (v2.7): the blocking lines, the trace.json keys still to answer and the verdict; the full report (the
  passing checks, notes, silent-option INFO lines, non-blocking WARNs) goes to WS/.finish_gate_report.txt, which
  the message names. A manual call prints the full report (and writes the same file).
  It blocks at most --max-blocks times per session (default 2; counted in
  WS/.finish_gate_state.json), then lets the session stop (exit 0, verdict still on stderr), so a FAIL the agent
  cannot fix (or a false alarm) never traps it. Settings JSON for the harness (.claude/settings.json of the run):

    {
      "hooks": {
        "Stop": [
          {
            "hooks": [
              {
                "type": "command",
                "command": "PYTHONNOUSERSITE=1 /path/to/python /path/to/Agent-FloPy/skills_v2/tools/finish_gate.py --hook --keys KEY1 KEY2",
                "timeout": 900
              }
            ]
          }
        ]
      }
    }

  "timeout" (seconds) must exceed --gate-budget-s (default 840 for the timeout of 900): the gate stops each check
  run after --timeout seconds or when its budget is used up, reports it as not checked (not as a FAIL), and skips
  the convergence test with an [INFO] when too little time is left. The harness writes the request to
  WS/.request.md for check 4.
"""

from __future__ import annotations

import argparse
import collections
import difflib
import hashlib
import json
import math
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

TOOLS = Path(__file__).resolve().parent
SKILLS = TOOLS.parent

REQUEST_FILE = ".request.md"     # the request, written into WS by the harness
KEYS_FILE = ".finish_gate_keys"  # the answer keys, written into WS by the harness
TRACE_FILE = "trace.json"        # the solver's one-line explanations of flagged items
PROV_FILE = "answer_provenance.json"     # where each answer was read (answer.py)
PARENT_LEVELS = 3                # .request.md / .finish_gate_keys are looked for this many folders above WS
HOOK_STDIN_S = 5.0               # --hook: no hook input on stdin within this time (or a terminal): a manual call
CACHE_FILE = ".finish_gate_cache.json"   # convergence results per simulation (inputs unchanged: not rerun)
ABLATE_ENV = "FINISH_GATE_ABLATE"        # ablation study of v2.7.1 (Agent-FloPy-bench/docs/ABLATION_PLAN.md)
ABLATE_PARTS = ("estimator", "statements", "physics", "convergence", "request")
STRONG = ("UNCONVERTED", "CONVERSION", "SIGN", "UNIT")   # request flags that block (UNIT: candidate, fix only)
MIN_ANSWER = 8                   # a trace.json line counts with at least this many characters (as trace_request)
MIN_NEWTON_ANSWER = 30           # ... the formulation answer: the formulation and a physical reason
MIN_CHECK_S = 10.0               # a check run gets at least this many seconds, even when the budget is used up
CHECK_RESERVE_S = 30.0           # the check runs leave this much of the budget to the request check and the notes
MIN_CONVERGE_S = 20.0            # the convergence test is skipped when less than this is left
CONVERGE_MARGIN_S = 15.0         # ... and ends this much before the gate's budget (its comparison runs after the runs)
REQUEST_TIMEOUT_S = 120.0        # trace_request normally takes < 1 s (largest seen on the development runs: 19 s)
MAX_NOTES = 5                    # silent-option [INFO] lines
STATEMENT_TIMEOUT_S = 120.0      # checks 9-11 together (provenance re-reads the output; the others take < 1 s)
PP_SHARE = 0.5                   # physics + placement (7-8) may use this share of the time left (the convergence test
PP_MAX_S = 300.0                 # ... gets the rest), and at most this many seconds
MIN_PP_S = 10.0                  # 7-8 are skipped with an [INFO] when less than this is available
RERUN_MAX_S = 120.0              # placement's no-pumping flow rerun of one simulation (placement.py --budget-s default)
RERUN_FRACTION = 0.6             # ... and at most this fraction of a simulation's share (the rest: reading its output)
MAX_NEW_LINES = 8                # blocking lines of checks 7-11 listed (each with its trace.json key)
PP_TOOLS = ("physics.py", "placement.py", "audit_defaults.py", "mf6_units.py")
PP_PREFIX = {"physics": "physics", "placement": "placement-auto"}   # trace.json keys "<prefix>:<check>:<sim folder>"


# ------------------------------------------------------------------------------------------------ answer.json
def check_answer(ws: Path, keys: list[str]) -> tuple[list[str], list[str], str]:
    """(fails, warns, summary) for WS/answer.json."""
    f = ws / "answer.json"
    if not f.exists():
        need = f" with the keys {', '.join(keys)}" if keys else ""
        return [f"answer.json missing in {ws}: write it{need} (numbers in the requested units; null only if the "
                "quantity does not exist)"], [], "missing"
    try:
        d = json.loads(f.read_text())
    except (json.JSONDecodeError, UnicodeDecodeError) as e:
        return [f"answer.json is not valid JSON ({e}); write it with json.dump"], [], "invalid"
    if not isinstance(d, dict):
        return [f"answer.json holds a {type(d).__name__}, not a JSON object of key: value"], [], "not an object"
    fails, warns = [], []

    def isnum(v):
        return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)

    for k in keys:
        if k not in d:
            near = difflib.get_close_matches(k, list(d), n=1, cutoff=0.6) or [
                x for x in d if x.lower().startswith(k.lower()) or k.lower().startswith(x.lower())]
            nested = [x for x, v in d.items() if isinstance(v, dict) and k in v]
            hint = (f"; found {near[0]!r}: use the exact key" if near else
                    f"; it is inside {nested[0]!r}: put it at the top level" if nested else "")
            fails.append(f"answer.json has no key {k!r}{hint}")
        elif d[k] is not None and not isnum(d[k]):
            fails.append(f"answer.json {k!r} = {d[k]!r} is not a number (or null): give the bare number in the "
                         "requested unit")
    if not keys:
        if not any(isnum(v) for v in d.values()):
            fails.append("answer.json has no numeric value")
        bad = [k for k, v in d.items() if v is not None and not isnum(v)]
        if bad:
            warns.append(f"answer.json values that are not numbers: {', '.join(bad[:5])} (requested keys must hold "
                         "numbers or null)")
    shown = ", ".join(f"{k}={d[k]!r}" for k in (keys or list(d))[:6] if k in d)
    return fails, warns, f"{len(d)} keys: {shown}"


# ------------------------------------------------------------------------------------------------ simulations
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


class Clock:
    """The gate's time budget (--gate-budget-s): every check run is capped by what is left of it."""

    def __init__(self, budget_s: float):
        self.t0 = time.time()
        self.budget = float(budget_s)

    def used(self) -> float:
        return time.time() - self.t0

    def left(self) -> float:
        return self.budget - self.used()

    def cap(self, timeout: float, reserve: float = CHECK_RESERVE_S) -> float:
        """timeout, cut to the time left before the reserve (at least MIN_CHECK_S)."""
        return max(min(timeout, self.left() - reserve), MIN_CHECK_S)


def run_tool(cmd: list[str], timeout: float, cwd: Path | None = None, env: dict | None = None) -> tuple[int | None, str]:
    """(exit code, stdout + stderr) of a check run; (None, "") when it was stopped after timeout seconds. The run
    and every process it started are stopped together (a check script started by check_all must not outlive it
    and hold the output pipe open). env: extra environment variables."""
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg", **(env or {}))
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env,
                         cwd=str(cwd) if cwd else None, start_new_session=True)
    try:
        out, err = p.communicate(timeout=timeout)
        return p.returncode, out + err
    except subprocess.TimeoutExpired:
        try:
            os.killpg(p.pid, signal.SIGKILL)
        except (ProcessLookupError, PermissionError, OSError):
            p.kill()
        try:
            p.communicate(timeout=10)
        except subprocess.TimeoutExpired:
            pass
        return None, ""


def tagged(text: str, tag: str) -> list[str]:
    return [l.strip() for l in text.splitlines() if l.startswith(f"[{tag}]")]


def _rel(p: Path, root: Path) -> str:
    try:
        return str(p.relative_to(root)) if p != root else "."
    except ValueError:
        return str(p)


def check_target(sim: Path) -> Path:
    """Where check_all must run for sim: the parent of a gwf/ + prt/ pair coupled through FMI (check_prt reads that
    layout only), else the simulation itself."""
    if sim.name in ("gwf", "prt") and (sim.parent / "gwf" / "mfsim.nam").exists() \
            and (sim.parent / "prt" / "mfsim.nam").exists():
        return sim.parent
    return sim


def check_sim(sim: Path, root: Path, timeout: float, clock: Clock | None = None) -> dict:
    """Normal termination and audit_defaults of one simulation."""
    rel = _rel(sim, root)
    r = {"sim": rel, "fails": [], "warns": [], "notes": [], "ran": False}
    lst = sim / "mfsim.lst"
    txt = lst.read_text(errors="replace") if lst.exists() else ""
    if not txt:
        r["fails"].append(f"{rel}: mfsim.lst missing, the simulation was never run")
        return r
    if "Normal termination" not in txt[-6000:]:
        err = re.search(r"ERROR REPORT:\s*\n\s*\n?\s*1\.\s*(.+)", txt)
        r["fails"].append(f"{rel}: MF6 did not end with 'Normal termination'"
                          + (f" ({err.group(1).strip()[:120]})" if err else "")
                          + ": results read from it are stale or missing; fix the input and rerun")
        return r
    r["ran"] = True
    tmo = clock.cap(timeout) if clock else timeout
    rc, out = run_tool([sys.executable, str(TOOLS / "audit_defaults.py"), str(sim), "--sim-only"], tmo)
    if rc is None:
        r["notes"].append(f"{rel}: audit_defaults timed out after {tmo:.0f} s (not checked)")
    else:
        r["fails"] += [f"{rel}: audit {l}" for l in tagged(out, "FAIL")]
        r["warns"] += [f"{rel}: audit {l}" for l in tagged(out, "WARN")]
    return r


def check_all_on(tgt: Path, root: Path, jobs: int, timeout: float, extra: list, clock: Clock | None = None) -> dict:
    """check_all (default options + the session's --pass options for this folder) on one target folder."""
    rel = _rel(tgt, root)
    r = {"fails": [], "warns": [], "notes": []}
    if extra:
        r["notes"].append(f"{rel}: check_all with the session's options {' '.join(extra)[:150]}")
    tmo = clock.cap(timeout) if clock else timeout
    rc, out = run_tool([sys.executable, str(TOOLS / "check_all.py"), str(tgt), "--jobs", str(jobs),
                        "--skip", "audit", *extra], tmo)
    if rc is None:
        r["notes"].append(f"{rel}: check_all timed out after {tmo:.0f} s (not checked)")
        return r
    r["fails"] = [f"{rel}: check_all {l}" for l in dict.fromkeys(tagged(out, "FAIL"))]
    r["warns"] = [f"{rel}: check_all {l}" for l in dict.fromkeys(tagged(out, "WARN"))]
    if "[ERROR]" in out:
        r["notes"].append(f"{rel}: a check script crashed (see check_all output)")
    return r


# ------------------------------------------------------------------------------------------------ session checks
CHECK_RE = re.compile(r"(check_all\.py|check_\w+\.py)$")
OPS = ("|", "||", "&", "&&", ";", ";;", "(", ")")


def _script_path(name: str) -> Path | None:
    """This toolkit's own copy of a check script named in a transcript (whatever path the session used)."""
    if name == "check_all.py":
        return TOOLS / "check_all.py"
    hits = sorted(SKILLS.glob(f"*-builder/scripts/{name}"))
    return hits[0] if hits else None


def check_calls(cmd: str, cwd: Path) -> tuple[list[dict], Path]:
    """Check-script calls in one shell command line: ([{script, args, cwd, key}], folder after the line). The
    working folder follows any 'cd DIR' that resolves to an existing folder; redirections are dropped;
    key = (script, WS, option NAMES) so a rerun with corrected numbers (e.g. --theis with the right S) replaces
    the earlier run of that check."""
    try:
        lx = shlex.shlex(cmd, posix=True, punctuation_chars=True)
        lx.whitespace_split = True
        toks = list(lx)
    except ValueError:
        return [], cwd
    out, here = [], cwd
    i = 0
    while i < len(toks):
        t = toks[i]
        if t == "cd" and i + 1 < len(toks) and toks[i + 1] not in OPS:
            d = Path(toks[i + 1]).expanduser()
            d = d if d.is_absolute() else (here / d)
            if "$" not in toks[i + 1] and d.is_dir():          # a failed or unresolvable cd keeps the folder
                here = d
            i += 2
            continue
        m = CHECK_RE.search(t)
        if m and t.endswith(".py"):
            args, j = [], i + 1
            while j < len(toks) and toks[j] not in OPS and not toks[j].startswith((">", "<")):
                args.append(toks[j])
                j += 1
            if args and args[-1].isdigit() and j < len(toks) and toks[j].startswith((">", "<")):
                args = args[:-1]                              # the 2 of 2>&1
            ws = next((x for x in args if not x.startswith("-")), ".")
            flags, k = [], 0
            while k < len(args):
                x = args[k]
                if x.startswith("--"):
                    flags.append(x)
                    if x == "--pass" and k + 1 < len(args):
                        flags.append(args[k + 1].split()[0] if args[k + 1].split() else "")
                        k += 1
                k += 1
            wsp = Path(ws).expanduser()
            wsp = wsp if wsp.is_absolute() else here / wsp
            out.append({"script": m.group(1), "args": args, "cwd": here,
                        "key": (m.group(1), str(wsp.resolve()) if wsp.exists() else str(wsp),
                                tuple(sorted(set(flags) - {"--jobs", "-j", "--timeout"})))})
            i = j
            continue
        i += 1
    return out, here


def session_calls(transcript: Path, cwd: Path) -> list[dict]:
    """Every check-script call of the session, in order, with the [FAIL] lines it printed then."""
    uses, calls_all, order, cur = {}, [], 0, cwd
    try:
        lines = transcript.read_text(errors="replace").splitlines()
    except OSError:
        return []
    for line in lines:
        try:
            d = json.loads(line)
        except json.JSONDecodeError:
            continue
        c = (d.get("message") or {}).get("content")
        if not isinstance(c, list):
            continue
        for b in c:
            if not isinstance(b, dict):
                continue
            if b.get("type") == "tool_use" and b.get("name") == "Bash":
                cmd = str((b.get("input") or {}).get("command", ""))
                calls, cur = check_calls(cmd, cur)
                # Claude Code keeps the folder between Bash calls only inside the project (the hook cwd); a cd
                # outside it is reset to the project folder
                if cur != cwd and cwd not in cur.resolve().parents:
                    cur = cwd
                if calls:
                    uses[b.get("id")] = calls
            elif b.get("type") == "tool_result" and b.get("tool_use_id") in uses:
                cont = b.get("content")
                txt = cont if isinstance(cont, str) else " ".join(
                    x.get("text", "") for x in (cont or []) if isinstance(x, dict))
                order += 1
                for call in uses[b["tool_use_id"]]:
                    call["order"], call["fails_then"] = order, [l.strip() for l in txt.splitlines()
                                                                 if l.strip().startswith("[FAIL]")]
                    calls_all.append(call)
    return calls_all


def session_checks(calls: list[dict]) -> list[dict]:
    """The LAST call of each distinct check (script, WS, option names), in session order."""
    last = {}
    for c in calls:
        last[c["key"]] = c
    return sorted(last.values(), key=lambda c: c["order"])


def session_pass_args(calls: list[dict], intent_only: bool = False) -> dict:
    """{check_all folder (resolved): the --pass / --skip options of the session's LAST check_all call on it that
    had any}: the agent's declared intent (--allow-timeout, --allow-dry, analytical options) for the gate's run.
    intent_only keeps the --skip options and the --allow-* flags inside --pass values (no analytical options)."""
    out = {}
    for c in calls:
        if c["script"] != "check_all.py":
            continue
        a, opts, k = c["args"], [], 0
        while k < len(a):
            if a[k] in ("--pass", "--skip") and k + 1 < len(a):
                val = a[k + 1]
                if intent_only and a[k] == "--pass":
                    key, _, rest = val.partition(":")
                    allow = [x for x in rest.split() if x.startswith("--allow")]
                    val = f"{key}:{' '.join(allow)}" if allow else ""
                if val:
                    opts += [a[k], val]
                k += 2
                continue
            k += 1
        if opts:
            out[c["key"][1]] = opts
    return out


def session_check_fails(calls: list[dict], timeout: float, covered: set = frozenset(),
                        max_reruns: int = 6, clock: Clock | None = None) -> tuple[list, list]:
    """Rerun, with THIS toolkit on the CURRENT model, the last call of every check the session ran that printed a
    FAIL (its own analytical options included). check_all calls without --pass, or on a folder the gate already
    checked with the session's options (covered), are skipped. Returns (FAIL lines still printed, notes)."""
    fails, notes = [], []
    todo = [c for c in session_checks(calls) if c["fails_then"]
            and not (c["script"] == "check_all.py" and ("--pass" not in c["args"] or c["key"][1] in covered))]
    for c in todo[-max_reruns:]:
        script = _script_path(c["script"])
        if script is None or not c["cwd"].is_dir():
            notes.append(f"session check {c['script']} not rerun (script or folder not found)")
            continue
        if clock is not None and clock.left() < CHECK_RESERVE_S:
            notes.append(f"session check {c['script']} not rerun (the finish check's time budget is used up)")
            continue
        rc, out = run_tool([sys.executable, str(script), *c["args"]], clock.cap(timeout) if clock else timeout,
                           cwd=c["cwd"])
        if rc is None:
            notes.append(f"session check {c['script']} rerun timed out (not checked)")
            continue
        fl = list(dict.fromkeys(l.strip() for l in out.splitlines() if l.startswith("[FAIL]")))
        shown = " ".join(shlex.quote(x) for x in c["args"])
        if fl:
            fails.append(f"session check `{c['script']} {shown[:160]}` (rerun now) still prints {len(fl)} FAIL: "
                         + " | ".join(x[:200] for x in fl[:3]))
        else:
            notes.append(f"session check {c['script']} printed FAIL earlier; the rerun now passes")
    return fails, notes


# ------------------------------------------------------------------------------------------------ main
def _mtime(p: Path) -> float:
    try:
        return p.stat().st_mtime
    except OSError:
        return 0.0


def signature(sim: Path) -> tuple:
    """What kind of simulation this is: its model types and package types (a sweep or sensitivity copy of the same
    model has the same signature; a flow, transport or particle model that answers another key does not)."""
    try:
        nam = (sim / "mfsim.nam").read_text(errors="replace")
    except OSError:
        return ()
    out = []
    for mtype, mfile in re.findall(r"^\s*(\w+6)\s+(\S+)", nam.split("BEGIN models")[-1].split("END models")[0]
                                   if "BEGIN models" in nam else "", re.I | re.M):
        try:
            pk = (sim / mfile.strip("'\"")).read_text(errors="replace")
        except OSError:
            pk = ""
        blk = re.search(r"BEGIN\s+packages(.*?)END\s+packages", pk, re.I | re.S)
        out.append((mtype.upper(), tuple(sorted({l.split()[0].upper() for l in (blk.group(1) if blk else "").splitlines()
                                                 if l.split() and not l.strip().startswith("#")}))))
    return tuple(sorted(out))


def ended_normally(sim: Path) -> bool:
    """mfsim.lst of sim ends with MF6's 'Normal termination' (a crashed, killed or never-run simulation does not)."""
    try:
        with open(sim / "mfsim.lst", "rb") as fh:
            fh.seek(0, 2)
            fh.seek(max(0, fh.tell() - 6000))
            return b"Normal termination" in fh.read()
    except OSError:
        return False


def partners(sim: Path, sims: list[Path]) -> set:
    """The simulations coupled to sim: its gwf/ + prt/ FMI partner, and the simulations whose output its FMI files
    read (the flow run of a transport or particle simulation)."""
    out = set()
    tgt = check_target(sim)
    if tgt != sim:
        out |= {tgt / "gwf", tgt / "prt"}
    try:
        if str(TOOLS) not in sys.path:
            sys.path.insert(0, str(TOOLS))
        import converge as C
        L = C.read_layout(sim)
        by = {s.resolve(): s for s in sims}
        for f in L.missing:
            d = (sim / f).parent.resolve()
            if d in by and d != sim.resolve():
                out.add(by[d])
    except Exception:  # noqa: BLE001
        pass
    return {s for s in out if (s / "mfsim.nam").is_file()}


def choose_sims(ws: Path, sims: list[Path], max_sims: int, prov: dict | None = None) -> tuple[list[Path], set]:
    """(simulations to check, the answer's source simulations). Candidates are the most recently run ones (those run
    before answer.json was written first). The last of them is a source, with its gwf/ + prt/ FMI partner, and so
    is every candidate of another KIND (model and package types differ: e.g. a GWT model and a PRT model that answer
    different keys). Candidates of a kind already covered are side runs (sweeps, sensitivity copies): their crashes
    and FAILs are listed as WARN, not blocking. A candidate that did not end normally is replaced as the source of
    its kind by the most recent run of that kind that did (v2.6.3), so a crashed closure test or a run killed at a
    time limit is a side run whenever a normal run of the same model exists. prov (answer_provenance()): when the answers' provenance names the
    simulations they were read from, those (with their flow / transport partners) are the sources and every other
    simulation is a side run; provenance for only some keys adds its simulations to the sources of the rule above."""
    if not sims:
        return [], set()
    t_ans = _mtime(ws / "answer.json") or float("inf")
    by_time = sorted(sims, key=lambda s: _mtime(s / "mfsim.lst"), reverse=True)
    before = [s for s in by_time if _mtime(s / "mfsim.lst") <= t_ans + 120.0]
    ordered = list(dict.fromkeys(before + by_time))
    if prov and prov.get("sources"):
        source = set(prov["sources"])
        for s in list(source):
            source |= partners(s, sims)
        if not prov.get("complete"):
            # keys without provenance: the newest-run rule, but only for a KIND of simulation the provenance does not
            # cover (v2.7: a side run of the same kind as a provenance source, e.g. the newest of a sweep, is not
            # taken as a source)
            kinds = {signature(s) for s in source}
            source |= {s for s in choose_sims(ws, sims, max_sims)[1] if signature(s) not in kinds}
        src = [s for s in ordered if s in source] + sorted(s for s in source if s not in ordered)
        others = [s for s in ordered if s not in source][:max(0, max_sims - len(src))]
        return list(dict.fromkeys(src + others)), source
    chosen = ordered[:max_sims]
    source, kinds, sigs = set(), set(), {}

    def sig_of(x):
        if x not in sigs:
            sigs[x] = signature(x)
        return sigs[x]
    for s in chosen:
        sig = sig_of(s)
        if s is chosen[0] or sig not in kinds:
            kinds.add(sig)
            # v2.6.3: a crashed or killed run (no Normal termination) is not the answer source when a run of the
            # same kind ended normally (a closure test that failed to converge, a run cut at a time limit): the most
            # recent normal one is, and the crashed one is a side run (its problems are WARN lines)
            if not ended_normally(s):
                s = next((x for x in ordered if sig_of(x) == sig and ended_normally(x)), s)
            source.add(s)
            tgt = check_target(s)
            if tgt != s:
                source |= {tgt / "gwf", tgt / "prt"}
    chosen = list(dict.fromkeys(chosen + [s for s in sims if s in source]))
    return chosen, source


# ------------------------------------------------------------------------------------------------ where the files are
def find_up(ws: Path, name: str, levels: int = PARENT_LEVELS) -> Path | None:
    """WS/name, or name in the nearest parent of WS that holds it (at most `levels` folders up): a manual call on a
    model folder finds the request and the keys of the task folder, as the Stop hook does."""
    d = Path(ws)
    for _ in range(levels + 1):
        if (d / name).is_file():
            return d / name
        if d.parent == d:
            break
        d = d.parent
    return None


def _same_number(a, b) -> bool:
    if not all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in (a, b)):
        return False
    a, b = float(a), float(b)
    if abs(a - b) <= 1e-9 * max(abs(a), abs(b), 1e-300):
        return True
    s = repr(a).lower()                                   # the answer rounded to its printed digits
    d = len(s.split(".")[1]) if "." in s and "e" not in s else None
    tol = 0.5 * 10.0 ** (-d) if d is not None else None
    return tol is not None and abs(a - b) <= tol * (1 + 1e-9) and tol <= 5e-3 * max(abs(a), 1e-300)


def _reading_sims(rd: dict, folder: Path, ws: Path, sims: list[Path]) -> set:
    """The simulation(s) under WS that one provenance reading was read from: the folder of its output file, else
    of its "ws" (a folder holding several simulations: the one with the reading's model type and name)."""
    wsr = ws.resolve()
    by = {s.resolve(): s for s in sims}
    for key in ("file", "ws"):
        v = rd.get(key)
        if not isinstance(v, str) or not v.strip():
            continue
        p = Path(v)
        p = p if p.is_absolute() else folder / p
        try:
            p = p.resolve()
        except OSError:
            continue
        d = p if p.is_dir() else p.parent
        for x in [d] + list(d.parents):
            if x in by:
                return {by[x]}
            if x == wsr or wsr not in x.parents:
                break
        if key == "ws" and d.is_dir() and (d == wsr or wsr in d.parents):
            mt = str(rd.get("mtype") or "").upper()
            mt = mt if mt.endswith("6") or not mt else mt + "6"
            mn = str(rd.get("model") or "").upper()
            below = [s for r, s in by.items() if r == d or d in r.parents]
            hit = []
            for s in below:
                try:
                    nam = (s / "mfsim.nam").read_text(errors="replace").upper()
                except OSError:
                    continue
                if (not mt or mt in nam) and (not mn or re.search(r"\b" + re.escape(mn) + r"\b", nam)):
                    hit.append(s)
            if len(hit) == 1:
                return set(hit)
    return set()


def _match_logged(value, log: list, key: str) -> dict:
    """{id: reading} of the logged readings that give value (answer.match_value: exact, rounded, unit factor, two
    readings combined); {} if none or answer.py cannot be imported."""
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        return {}
    try:
        if str(TOOLS) not in sys.path:
            sys.path.insert(0, str(TOOLS))
        import answer as A
        m = A.match_value(float(value), [r for r in log if isinstance(r, dict)], key)
        return dict(m[1]) if m else {}
    except Exception:  # noqa: BLE001
        return {}


def answer_provenance(ws: Path, sims: list[Path], keys: list[str]) -> dict:
    """The answers' provenance record, wherever the solver's answer.py wrote it: WS/answer_provenance.json or one in
    a simulation folder (or a folder between it and WS). The copy chosen records the most answer keys with readings
    of simulations under WS (v2.7: keys with a recorded entry first, then keys matched only by value against the
    file's readings log), then the most keys whose value equals answer.json, then the one nearest to the
    simulations it names. {"file", "sources" (simulations the answers were read from), "complete" (every key),
    "keys": {key: [sims]}, "line", "others": [copies that differ]}"""
    out = {"file": None, "sources": [], "complete": False, "keys": {}, "line": "", "others": []}
    try:
        ans = json.loads((ws / "answer.json").read_text())
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        ans = None
    if not isinstance(ans, dict):
        return out
    klist = list(keys) or [k for k, v in ans.items() if isinstance(v, (int, float)) and not isinstance(v, bool)]
    dirs = {ws}
    for s in sims:
        d = s
        while d != ws and ws in d.parents:
            dirs.add(d)
            d = d.parent
    files = sorted((d / PROV_FILE for d in dirs if (d / PROV_FILE).is_file()), key=lambda p: (len(p.parts), str(p)))
    scored = []
    for f in files:
        try:
            d = json.loads(f.read_text())
        except (OSError, json.JSONDecodeError, UnicodeDecodeError):
            continue
        ks = d.get("keys") if isinstance(d, dict) and isinstance(d.get("keys"), dict) else {}
        log = d.get("readings") if isinstance(d, dict) and isinstance(d.get("readings"), list) else []
        per, eq, real = {}, 0, 0
        for k in klist:
            e = ks.get(k)
            byval = False
            if (not isinstance(e, dict) or not isinstance(e.get("readings"), dict) or not e["readings"]) and log:
                # v2.7: a key without an entry (answer.json written by other code) matched by value against the
                # readings this file logged, as provenance.py does; such a match ranks below a recorded entry
                m = _match_logged(ans.get(k), log, k)
                e, byval = ({"readings": m, "value": None}, True) if m else (e, False)
            if not isinstance(e, dict) or not isinstance(e.get("readings"), dict) or not e["readings"]:
                continue
            real += not byval
            ss = set()
            for rd in e["readings"].values():
                if isinstance(rd, dict):
                    ss |= _reading_sims(rd, f.parent, ws, sims)
            if ss:
                per[k] = sorted(ss)
            eq += _same_number(ans.get(k), e.get("value"))
        if not per:
            continue
        named = {s for v in per.values() for s in v}
        dist = min((len(s.relative_to(f.parent).parts) if f.parent in s.parents or s == f.parent else 99)
                   for s in named)
        scored.append(((-real, -len(per), -eq, dist, len(f.parts)), f, per))
    if not scored:
        return out
    scored.sort(key=lambda x: (x[0], str(x[1])))
    _, f, per = scored[0]
    out.update(file=f, keys=per, sources=sorted({s for v in per.values() for s in v}),
               complete=len(per) == len(klist) and bool(klist))
    out["others"] = [g for _, g, p in scored[1:] if p != per]
    rel = _rel(f.parent, ws)
    out["line"] = (f"{PROV_FILE} " + ("in WS" if f.parent == ws else f"in {rel} (next to the answer's simulation)")
                   + f": the answers were read from {', '.join(_rel(s, ws) for s in out['sources'])}"
                   + ("" if out["complete"] else f" ({len(per)} of {len(klist)} keys)")
                   + (f"; differs from {', '.join(_rel(g.parent, ws) + '/' + PROV_FILE for g in out['others'][:3])} "
                      "(not used)" if out["others"] else ""))
    return out


def statement_dirs(ws: Path, sources) -> list[Path]:
    """The folders where the solver's statements (estimate.json, placement.json, trace.json) are accepted: each
    answer-source folder and its parents up to WS, nearest to an answer source first, WS last."""
    dist = {}
    for s in sources or []:
        d, n = Path(s), 0
        while True:
            dist[d] = min(dist.get(d, n), n)
            if d == ws or ws not in d.parents:
                break
            d, n = d.parent, n + 1
    dist.pop(ws, None)
    return sorted(dist, key=lambda d: (dist[d], str(d))) + [ws]


def _load_json(p: Path):
    try:
        return json.loads(p.read_text())
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        return None


def locate_statement(ws: Path, dirs: list[Path], name: str) -> tuple[Path | None, str]:
    """(the copy of statement file `name` to check, a note on where it is): the one nearest to an answer source;
    the note names the copies that differ from it (not used)."""
    found = [d / name for d in dirs if (d / name).is_file()]
    if not found:
        return None, ""
    use = found[0]
    differ = [f for f in found[1:] if _load_json(f) != _load_json(use)]
    note = "" if use.parent == ws else f"in {_rel(use.parent, ws)}, next to the answer's simulation"
    if differ:
        note += ("; " if note else "") + ", ".join(_rel(f, ws) for f in differ[:3]) + " differs (not used)"
    return use, note


# ------------------------------------------------------------------------------------------------ trace.json
def _key(s) -> str:
    """A trace.json key as compared (as trace_request compares them: no case, single spaces, no quotes)."""
    return re.sub(r"\s+", " ", str(s).replace("−", "-").replace("×", "x").strip().strip("\"'`")).lower()


def read_trace(ws: Path, f: Path | None = None) -> tuple[dict, str]:
    """({compared key: answer} of WS/trace.json (or f), problem text or "")."""
    f = f or ws / TRACE_FILE
    if not f.exists():
        return {}, ""
    name = TRACE_FILE if f.parent == ws else _rel(f, ws)
    try:
        d = json.loads(f.read_text())
    except (json.JSONDecodeError, UnicodeDecodeError, OSError) as e:
        return {}, f"{name} is not valid JSON ({e}): none of its lines count; write it with json.dump"
    if not isinstance(d, dict):
        return {}, f"{name} holds a {type(d).__name__}, not a JSON object of key: one-line reason"
    return {_key(k): str(v).strip() for k, v in d.items()}, ""


def read_traces(ws: Path, dirs: list[Path]) -> tuple[dict, list, list]:
    """WS/trace.json and the trace.json files next to the answer sources (statement_dirs), merged: ({key: answer},
    problems, the files read besides WS/trace.json). A key answered in several: WS's line, unless too short."""
    answers, probs, used = read_trace(ws)[0], [], []
    p = read_trace(ws)[1]
    if p:
        probs.append(p)
    for d in dirs:
        f = d / TRACE_FILE
        if d == ws or not f.is_file():
            continue
        a, p = read_trace(ws, f)
        if p:
            probs.append(p)
            continue
        used.append(f)
        for k, v in a.items():
            if len(answers.get(k, "")) < MIN_ANSWER:
                answers[k] = v
    return answers, probs, used


def _cut(s: str, n: int) -> str:
    s = " ".join(str(s).split())
    return s if len(s) <= n else s[:n - 3] + "..."


# ------------------------------------------------------------------------------------------------ 4. request
REQUEST_HINT = {"UNCONVERTED": "conversion missed?", "CONVERSION": "mis-converted, or derived?",
                "UNIT": "a flux per area multiplied by a cell size (the package takes the flux itself)?",
                "SIGN": "wrong sign? (MF6 takes withdrawal as a negative rate)", "NOT FOUND": "derived, unused, or forgotten?"}


def api_run_of(sim: Path) -> str:
    """physics.api_run: why sim's output comes from a run driven through the MF6 API ("" if not)."""
    try:
        if str(TOOLS) not in sys.path:
            sys.path.insert(0, str(TOOLS))
        import physics as PH
        return PH.api_run(sim)
    except Exception:  # noqa: BLE001
        return ""


def request_check(ws: Path, req: Path, max_sims: int, clock: Clock, answers: dict | None = None,
                  sources=None) -> dict:
    """trace_request on the answer sources (sources: the gate's; answers: trace.json as the gate merged it).
    {"line", "fails", "warns", "keys": [(key, placeholder, blocks)]}"""
    r = {"line": "", "fails": [], "warns": [], "keys": []}
    if not req.is_file():
        r["line"] = f"request: not checked (no {req})"
        return r
    try:
        text = req.read_text(errors="replace")
        if str(TOOLS) not in sys.path:
            sys.path.insert(0, str(TOOLS))
        import trace_request as T
    except Exception as e:  # noqa: BLE001   (a broken tool must not block the solver)
        r["line"] = f"request: not checked (trace_request unavailable: {type(e).__name__}: {e})"
        return r
    box = {}

    def work():
        try:
            box["res"] = T.trace(ws, text, max_sims=max_sims, answers=answers, sources=sources)
        except Exception as e:  # noqa: BLE001
            box["err"] = f"{type(e).__name__}: {e}"
    th = threading.Thread(target=work, daemon=True)
    th.start()
    wait = max(min(REQUEST_TIMEOUT_S, clock.left() - MIN_CONVERGE_S), MIN_CHECK_S)
    th.join(wait)
    if th.is_alive() or "err" in box:
        r["line"] = ("request: not checked (" + (f"trace_request did not finish in {wait:.0f} s" if th.is_alive()
                                                 else f"trace_request failed: {_cut(box['err'], 160)}") + ")")
        return r
    res = box["res"]
    if res.get("skip"):
        r["line"] = f"request: not checked ({res['skip']})"
        return r
    strong = [q for q in res["unanswered"] if q.flag in STRONG]
    weak = [q for q in res["unanswered"] if q.flag not in STRONG]
    api = [s for s in (sources or []) if api_run_of(Path(s))]
    if api:          # v2.6.3: rates set at run time through the MF6 API are not in the input files
        # only a quantity the driver script handles (found as a script literal, not in a model input file: the
        # value set at run time); a raw value sitting in an input file (2.5 W/m/K in CND KTS) keeps its flag
        moved = [q for q in strong if q.flag in ("UNCONVERTED", "CONVERSION") and "is a literal of" in (q.how or "")]
        strong = [q for q in strong if q not in moved]
        for q in moved:
            r["warns"].append(f"request: {q.flag} \"{q.label}\" (\"...{_cut(q.context, 70)}...\"): {_cut(q.how, 160)} -> "
                              f"the answer source {_rel(api[0], ws)} was driven through the MF6 API, where values set "
                              "at run time are not in the input files (not judged; answer it in trace.json if you "
                              "like)")
            r["keys"].append((q.label, "<how the value is set at run time>", False))
    for q in [q for q in strong if q.flag == "UNIT"]:
        r["fails"].append(f"request: UNIT \"{q.label}\" (\"...{_cut(q.context, 90)}...\"): {_cut(q.how, 260)} -> "
                          f"{REQUEST_HINT['UNIT']} Fix the model (fix only: a trace.json line does not release it)")
    strong = [q for q in strong if q.flag != "UNIT"]
    for q in strong:
        r["fails"].append(f"request: {q.flag} \"{q.label}\" (\"...{_cut(q.context, 90)}...\"): {_cut(q.how, 260)} -> "
                          f"{REQUEST_HINT[q.flag]} Fix the model (model units {res.get('model_units', 'm, d')}; "
                          f"skills_v2/tools/units.py), rerun, update answer.json; or, if the model is right, answer "
                          f"it in trace.json under \"{q.label}\"")
        r["keys"].append((q.label, "<how it enters the model in model units, or why it is not needed>", True))
    for q in weak:
        r["warns"].append(f"request: {q.flag} \"{q.label}\" (\"...{_cut(q.context, 70)}...\"): {_cut(q.how, 160)} -> "
                          f"{REQUEST_HINT.get(q.flag, '?')} (check it; answer it in trace.json if the model is right)")
        r["keys"].append((q.label, "<how it enters the model, or why it is not needed>", False))
    r["line"] = (f"request ({req.name}): {len(res['quantities'])} quantities traced into "
                 f"{', '.join(res['sims']) or '?'}: {len(strong)} unit/sign flag(s) unanswered, {len(weak)} NOT FOUND, "
                 f"{len(res['answered'])} answered in {TRACE_FILE}"
                 + (f" ({res['more']} more not found, not listed)" if res.get("more") else ""))
    return r


# ------------------------------------------------------------------------------------------------ 5. convergence
VARIANT_NAMES = {"time": "time steps", "solver": "solver closure", "newton": "formulation",
                 "unconverged": "own time steps", "all": "test"}
CONVERGE_ASK = {   # what to do with an unanswered convergence WARN (the converge line before it says how to fix it)
    "time": "fix it as said, or, if the request PRESCRIBES these time steps, keep them and answer in trace.json: "
            "\"{key}\": \"the request prescribes these time steps\" (or another one-line reason)",
    "solver": "fix it as said, or answer in trace.json: \"{key}\": \"<one-line reason>\"",
    "newton": "give the formulation you chose and its physical reason in trace.json: \"{key}\": \"<Newton or "
              "standard>: <the physical reason>\" (\"use Newton\" alone is not an answer; if you change the "
              "formulation, rerun and update answer.json)",
    "unconverged": "fix it as said, or answer in trace.json: \"{key}\": \"<one-line reason>\"",
}
CONVERGE_PLACEHOLDER = {
    "time": "<why the answer may keep this time-step dependence, e.g. the request prescribes these time steps>",
    "newton": "<the formulation chosen (Newton or standard) and its physical reason>",
}


STEADY = re.compile(r"no transient stress period")      # a time-step test that is not needed: no note


def converge_key(variant: str, rel: str) -> str:
    return f"converge:{variant}:{rel}"


def answer_problem(variant: str, text: str) -> str:
    """Why a trace.json line does not answer a convergence WARN ("" if it does)."""
    t = text.strip()
    if len(t) < MIN_ANSWER:
        return "no answer" if not t else "the answer is too short"
    if variant == "newton" and (not re.search(r"newton|standard|picard", t, re.I) or len(t) < MIN_NEWTON_ANSWER):
        return "the answer must name the formulation chosen (Newton or standard) and its physical reason"
    return ""


def _tag(line: str) -> str:
    m = re.match(r"\[(FAIL|WARN|INFO|SKIP)\]", line)
    return m.group(1) if m else "INFO"


def converge_items(C, R: dict) -> list:
    """[[variant, tag, line]] of a converge.test_sim result: converge.verdict per variant (its own wording and
    thresholds); "unconverged" for the run's own steps that did not converge, "all" when nothing was tested."""
    if R.get("status") != "tested":
        return [["all", _tag(l), l] for l in C.verdict(R)]
    base = C.verdict(dict(R, variants={}))
    out = [["unconverged", _tag(l), l] for l in base]
    for v, V in R["variants"].items():
        out += [[v, _tag(l), l] for l in C.verdict(dict(R, variants={v: V}))[len(base):]]
    return out


def _tool_version() -> str:
    h = hashlib.sha1()
    for f in ("converge.py", "newton_check.py"):
        try:
            h.update((TOOLS / f).read_bytes())
        except OSError:
            pass
    return h.hexdigest()[:12]


def inputs_hash(C, sim: Path) -> str | None:
    """sha1 of every input file of sim (as converge copies them; files above 1 GB by size and time)."""
    try:
        L = C.read_layout(sim)
        h = hashlib.sha1()
        for f in sorted(L.inputs):
            p = sim / f
            h.update(f"\0{f}\0".encode())
            if L.inputs[f] > (1 << 30):
                h.update(f"{L.inputs[f]} {p.stat().st_mtime_ns}".encode())
                continue
            with open(p, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk)
        h.update(("missing:" + ",".join(sorted(L.missing))).encode())
        return h.hexdigest()
    except Exception:  # noqa: BLE001   (unreadable: never cached)
        return None


def _load_cache(ws: Path) -> dict:
    try:
        d = json.loads((ws / CACHE_FILE).read_text())
        return d if isinstance(d, dict) else {}
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        return {}


def _save_cache(ws: Path, cache: dict):
    for part in ("converge", "physics", "placement"):
        sec = cache.get(part, {})
        if isinstance(sec, dict) and len(sec) > 16:      # keep the 16 most recent simulations
            cache[part] = dict(sorted(sec.items(), key=lambda kv: kv[1].get("t", 0))[-16:])
    try:
        tmp = ws / (CACHE_FILE + ".tmp")
        tmp.write_text(json.dumps(cache, indent=1))
        tmp.replace(ws / CACHE_FILE)
    except OSError:
        pass


def _variant_state(lines: list) -> str:
    """A short state of one variant from its verdict lines."""
    first = lines[0]
    t = _tag(first)
    if t in ("FAIL", "WARN"):
        return t
    if t == "SKIP":
        return "not needed (steady state)" if STEADY.search(first) else "not tested"
    if ": not needed:" in first:
        return "not triggered" if ": formulation:" in first else "not needed"
    if "ok, not tested" in first:
        return "ok (closure already at its limit)"
    m = re.search(r"\) = ([\d.eE+-]+ ?%) of ", first)
    return f"ok ({m.group(1)})" if m else "ok"


def prescribed_steps(sim: Path, presc: list) -> str:
    """The request's time-step phrase when the simulation uses exactly the steps it prescribes (trace_request
    prescribed_steps / steps_followed: step length, number of steps, periods, multiplier; ATS: never), else ""."""
    if not presc:
        return ""
    try:
        import converge as C
        import mf6_read as MR
        import mf6_units as MU
        import trace_request as T
        info = MR.tdis_info(sim)
        if info.get("ats_file"):
            return ""
        flags = C.transient_periods(C.read_layout(sim), len(info["perioddata"]))
        ok, have = T.steps_followed(presc, info["perioddata"], flags, MU.time_units(sim))
    except Exception:  # noqa: BLE001
        return ""
    return "; ".join(f"'{d['phrase']}'" for d in presc) + f" (the model: {have})" if ok else ""


PRESCRIBED_PLACEHOLDER = "<why the answer may keep this time-step error: the request prescribes these steps>"


def converge_check(ws: Path, sims: list, budget_s: float, clock: Clock, answers: dict, progress=None,
                   req_text: str | None = None) -> dict:
    """converge.py (time, solver, and the triggered formulation check) on the answer sources that ended normally,
    cached per simulation. req_text: the request; when it prescribes the time steps and a simulation uses exactly
    them, a time-step WARN is an INFO line (with the measured change) and a time-step FAIL a WARN answerable in
    trace.json. {"lines", "notes", "fails", "keys"}"""
    r = {"lines": [], "notes": [], "fails": [], "keys": [], "tested": 0, "cached": 0}
    if budget_s <= 0:
        r["lines"].append("convergence: off (--converge-budget-s 0)")
        return r
    if not sims:
        r["lines"].append("convergence: not tested (no answer-source simulation ended normally)")
        return r
    try:
        if str(TOOLS) not in sys.path:
            sys.path.insert(0, str(TOOLS))
        import converge as C
    except Exception as e:  # noqa: BLE001
        r["lines"].append(f"convergence: not tested (converge.py unavailable: {type(e).__name__}: {e})")
        return r
    cache = _load_cache(ws)
    conv = cache.setdefault("converge", {})
    tool = _tool_version()
    t_start = time.time()
    try:
        import trace_request as T
        presc = T.prescribed_steps(req_text) if req_text else []
    except Exception:  # noqa: BLE001
        presc = []

    def avail() -> float:
        return min(budget_s - (time.time() - t_start), clock.left() - CONVERGE_MARGIN_S)
    results, todo = {}, []
    for s in sims:
        rel, sig = _rel(s, ws), json.dumps(signature(s))
        h = inputs_hash(C, s)
        e = conv.get(rel)
        # a result cut short by the time budget is redone only when this call has clearly more time for it (an
        # even share of what is left, 1.5 x its budget then); otherwise an unchanged model is never rerun
        if h and e and e.get("sig") == sig and e.get("inputs") == h and e.get("tool") == tool \
                and (not e.get("limited") or avail() / len(sims) <= 1.5 * e.get("budget_s", 0.0) + 1.0):
            results[s] = (e, True)
        else:
            todo.append((s, rel, sig, h))
    for k, (s, rel, sig, h) in enumerate(todo):
        share = avail() / (len(todo) - k)
        if share < MIN_CONVERGE_S:
            line = (f"[SKIP] {s.name}: not tested: the finish check's time budget is used up ({clock.used():.0f} of "
                    f"{clock.budget:.0f} s); run python skills_v2/tools/converge.py {s} yourself")
            results[s] = ({"items": [["all", "SKIP", line]], "limited": True, "budget_s": 0.0}, False)
            continue
        if progress:
            progress(f"finish_gate: convergence test of {rel} (up to {share:.0f} s; cached for later calls) ...")
        try:
            R = C.test_sim(s, budget_s=share, jobs=2)          # time, newton (when triggered), solver; no extend
            items = converge_items(C, R)
        except Exception as e:  # noqa: BLE001
            R, items = {}, [["all", "SKIP", f"[SKIP] {s.name}: not tested: converge.py failed ({type(e).__name__}: "
                                            f"{_cut(str(e), 160)})"]]
        e = {"sig": sig, "inputs": h, "tool": tool, "budget_s": round(share, 1), "t": time.time(),
             "limited": any(t == "SKIP" and "budget" in l for _, t, l in items), "items": items,
             "seconds": R.get("seconds")}
        if h:
            conv[rel] = e
            _save_cache(ws, cache)                        # after every simulation: a stopped gate keeps what it did
        results[s] = (e, False)
    for s in sims:
        e, cached = results[s]
        rel = _rel(s, ws)
        by = {}
        for v, t, l in e["items"]:
            by.setdefault(v, []).append(l)
        if list(by) == ["all"] and all(_tag(l) != "FAIL" for l in by["all"]):   # nothing tested: information only
            body = re.sub(r"^\[\w+\]\s*", "", by["all"][0])
            body = body[len(s.name) + 2:] if body.startswith(f"{s.name}: ") else body
            r["lines"].append(f"convergence {rel}: [INFO] {_cut(body, 300)} (not blocking)")
            continue
        states = []
        for v, lines in by.items():
            st = _variant_state(lines)
            key = converge_key(v, rel)
            pres = prescribed_steps(s, presc) if v == "time" and any(_tag(l) in ("WARN", "FAIL") for l in lines) \
                else ""
            for l in lines:
                t, body = _tag(l), re.sub(r"^\[\w+\]\s*", "", l)
                body = body[len(s.name) + 2:] if body.startswith(f"{s.name}: ") else body
                m = re.search(r"\) = ([\d.eE+-]+ ?%) of ", body)
                if pres and t == "WARN":                  # the request prescribes these steps: information
                    st = f"prescribed by the request ({m.group(1) if m else '?'} change: INFO, not blocking)"
                    r["notes"].append(f"convergence {rel}: [INFO] the request prescribes these time steps, and the "
                                      f"model uses them ({_cut(pres, 140)}): {_cut(body, 220)}")
                    continue
                if pres and t == "FAIL":                  # ... but the change is above the FAIL threshold
                    why = answer_problem(v, answers.get(_key(key), ""))
                    if not why:
                        st = "FAIL with the prescribed steps, answered in trace.json"
                        r["notes"].append(f"{key} answered in {TRACE_FILE}: {_cut(answers[_key(key)], 150)}")
                        continue
                    st = "FAIL with the prescribed steps (a WARN to answer)"
                    r["fails"].append(f"convergence {rel}: {body} -> the request prescribes these time steps and the "
                                      f"model uses them ({_cut(pres, 140)}), but halving them changes the result "
                                      "beyond the FAIL threshold -> WARN not answered"
                                      + ("" if why == "no answer" else f" ({why})") + ": keep the prescribed steps and "
                                      f"answer in trace.json: \"{key}\": \"<why the answer may keep this time-step "
                                      "error>\" (or refine the steps if the request allows it)")
                    r["keys"].append((key, PRESCRIBED_PLACEHOLDER, True))
                    continue
                if t == "FAIL":
                    r["fails"].append(f"convergence {rel}: {body}")
                elif t == "WARN":
                    why = answer_problem(v, answers.get(_key(key), ""))
                    if not why:
                        st = "WARN, answered in trace.json"
                        r["notes"].append(f"{key} answered in {TRACE_FILE}: {_cut(answers[_key(key)], 150)}")
                        continue
                    r["fails"].append(f"convergence {rel}: {body} -> WARN not answered"
                                      + ("" if why == "no answer" else f" ({why})") + ": "
                                      + CONVERGE_ASK.get(v, CONVERGE_ASK["solver"]).format(key=key))
                    r["keys"].append((key, CONVERGE_PLACEHOLDER.get(v, "<one-line reason>"), True))
                elif (t == "SKIP" and not STEADY.search(l)) or (t == "INFO" and l is not lines[0]):
                    r["notes"].append(f"convergence {rel}: {_cut(body, 260)}")
            states.append(f"{VARIANT_NAMES.get(v, v)} {st}")
        if cached:
            how = "cached: inputs unchanged since the test"
        elif e.get("seconds") is not None:
            how = f"{e['seconds']:.0f} s"
        else:
            how = ""
        r["lines"].append(f"convergence {rel}: {', '.join(states)}" + (f" ({how})" if how else ""))
        r["tested"] += not cached
        r["cached"] += cached
    return r


# ------------------------------------------------------------------------------------------------ 7-11: items
def _item(check: str, text: str, keys=(), fix_only: bool = False, order: int = 1) -> dict:
    """One blocking item of checks 7-11. fix_only: a FAIL, fixed in the model only; else it is released by a one-line
    answer in trace.json under each of keys [(key, placeholder)]. order: 0 FAIL, 1 flagged item, 2 missing statement."""
    return {"check": check, "text": text, "keys": list(keys), "fix_only": fix_only, "order": order}


def _answered(answers: dict, key: str) -> str:
    a = answers.get(_key(key), "")
    return a if len(a) >= MIN_ANSWER else ""


CARRIES_RE = re.compile(r"\b(water|inflow|recharge|infiltration|seepage|groundwater|leak\w*|it)\b[^.]{0,80}?\b"
                        r"(carr(?:y|ies|ying)|contain(?:s|ing)?|enters? with|at a concentration)\b", re.I)


def candidates() -> set:
    """v2.7 candidate rules ($AGENT_FLOPY_CANDIDATES "all" or a comma list: ath2, cnc, trace), evaluated offline
    before they become the default (scratch/gate_eval_v27)."""
    v = os.environ.get("AGENT_FLOPY_CANDIDATES", "").strip().lower()
    return {"ath2", "cnc", "trace"} if v in ("1", "all", "yes") else {x.strip() for x in v.split(",") if x.strip()}


_CNC_CARRIES = [False]


def cnc_carries(req: Path) -> bool:
    """Candidate "cnc" on, and the request says the entering water carries a value (CARRIES_RE)."""
    if "cnc" not in candidates():
        return False
    try:
        return bool(CARRIES_RE.search(req.read_text(errors="replace"))) if req.is_file() else False
    except OSError:
        return False


# ------------------------------------------------------------------------------------------------ 12. species chains
def _blocks(path: Path) -> dict:
    """{BLOCK: [token rows]} of an MF6 text input file (comments dropped); {} if unreadable."""
    out, cur = {}, None
    try:
        text = path.read_text(errors="replace")
    except OSError:
        return out
    for line in text.splitlines():
        t = re.split(r"[#!]", line, maxsplit=1)[0].split()
        if not t:
            continue
        if t[0].upper() == "BEGIN" and len(t) > 1:
            cur = t[1].upper() + (f" {t[2]}" if t[1].upper() == "PERIOD" and len(t) > 2 else "")
            out.setdefault(cur, [])
        elif t[0].upper() == "END":
            cur = None
        elif cur:
            out[cur].append(t)
    return out


def _sim_models(sim: Path) -> dict:
    """{model name: (type, {pname: (ftype, file)})} of a simulation folder (mfsim.nam and the model name files)."""
    out = {}
    for r in _blocks(sim / "mfsim.nam").get("MODELS", []):
        if len(r) < 2:
            continue
        mt, nam = r[0].upper(), sim / r[1]
        name = r[2] if len(r) > 2 else Path(r[1]).stem
        pk = {}
        for q in _blocks(nam).get("PACKAGES", []):
            if len(q) >= 2:
                ft = q[0].upper()
                pk[(q[2] if len(q) > 2 else f"{ft[:-1]}").upper()] = (ft, sim / q[1])
        out[name.upper()] = (mt, pk)
    return out


def _aux_values(f: Path, aux: str) -> tuple:
    """The values of auxiliary column `aux` in the first PERIOD block of a list package (as text)."""
    b = _blocks(f)
    opts = b.get("OPTIONS", [])
    auxes = [x.upper() for r in opts if r[0].upper() in ("AUXILIARY", "AUX") for x in r[1:]]
    if aux.upper() not in auxes:
        return ()
    bn = any(r[0].upper() == "BOUNDNAMES" for r in opts)
    per = sorted((k for k in b if k.startswith("PERIOD ") and k.split()[1].isdigit()), key=lambda k: int(k.split()[1]))
    if not per:
        return ()
    ia = auxes.index(aux.upper())
    vals = []
    for r in b[per[0]]:
        col = len(r) - len(auxes) - (1 if bn else 0) + ia
        if 0 <= col < len(r):
            vals.append(r[col])
    return tuple(vals[:200])


def _species_sig(pk: dict) -> str:
    """What makes a transport model a species: the text of its reaction packages (MST / IST / EST / SRC options and
    arrays, comments and blank lines dropped). Equal for variants of one species (finer grid, tighter closure)."""
    parts = []
    for ft, f in sorted(pk.values(), key=lambda x: x[0]):
        if ft in ("MST6", "IST6", "EST6"):
            try:
                txt = "\n".join(" ".join(re.split(r"[#!]", l, maxsplit=1)[0].split())
                                for l in f.read_text(errors="replace").splitlines())
            except OSError:
                txt = ""
            parts.append(ft + ":" + "\n".join(l for l in txt.splitlines() if l and not l.upper().startswith(
                ("SAVE_FLOWS", "SORBATE", "BUDGET", "CIM", "PRINT"))))
    return "|".join(parts)


def _extract_only(f: Path) -> bool:
    """A WEL file whose every rate is <= 0 (it only extracts water); False when a rate cannot be read."""
    b = _blocks(f)
    opts = b.get("OPTIONS", [])
    naux = sum(len(r) - 1 for r in opts if r[0].upper() in ("AUXILIARY", "AUX"))
    bn = any(r[0].upper() == "BOUNDNAMES" for r in opts)
    rates = []
    for k, rows in b.items():
        if not k.startswith("PERIOD"):
            continue
        for r in rows:
            col = len(r) - 1 - naux - (1 if bn else 0)
            try:
                rates.append(float(r[col]))
            except (ValueError, IndexError):
                return False
    return bool(rates) and all(q <= 0 for q in rates)


def chain_check(ws: Path, sources) -> dict:
    """v2.7 (skill gap G2): the species of a chain need their own source concentration and one flow field.
    (a) two or more transport models (GWT / GWE) of different species (their MST / IST / EST input differs) among the
    answer sources whose SSM reads the same AUX column, with the same non-zero values, of the same flow package ->
    a blocking item "chain:aux:<package>:<aux>" (WARN: every species
    gets the same source concentration; answer it if they really have equal source values);
    (b) two or more answer-source simulations that each hold a flow and a transport model of different species
    (sequential passes) whose flow models differ in their package types (a WEL that only extracts is a scenario
    setting and not compared)
    -> "chain:gwf:<sim>|<sim>" (FAIL unless the request asks for
    different flow scenarios: answer that in trace.json). Step 2b: HTR01 / MTR05 v25 (one aux for every species:
    cis-DCE x4.3, NO3 +26 %), MTR05 v262 (the nitrate pass without the lagoon WEL: +21 %)."""
    out = {"items": [], "line": ""}
    srcs = sorted({Path(s) for s in sources if (Path(s) / "mfsim.nam").is_file()})
    reads, passes = {}, []
    for sim in srcs:
        try:
            models = _sim_models(sim)
        except Exception:  # noqa: BLE001
            continue
        flows = {n: pk for n, (mt, pk) in models.items() if mt == "GWF6"}
        trans = {n: pk for n, (mt, pk) in models.items() if mt in ("GWT6", "GWE6")}
        sigs = {n: _species_sig(pk) for n, pk in trans.items()}
        if flows and trans:
            # a WEL that only extracts water is a scenario setting (with / without pumping), not part of the flow
            # field a chain shares: left out of the comparison (step 2b HTR02: passes with and without the wells)
            passes.append((sim, sorted(ft for pk in flows.values() for ft, f in pk.values()
                                       if ft not in ("OC6", "IMS6", "OBS6") and not (ft == "WEL6" and _extract_only(f))),
                           frozenset(sigs.values())))
        for tn, tpk in trans.items():
            for pname, (ft, f) in tpk.items():
                if ft != "SSM6":
                    continue
                for r in _blocks(f).get("SOURCES", []):
                    if len(r) >= 3 and r[1].upper() in ("AUX", "AUXMIXED"):
                        fp = next(((fpk[r[0].upper()][1]) for fpk in flows.values() if r[0].upper() in fpk), None)
                        if fp is None:
                            continue
                        key = (r[0].upper(), r[2].upper(), _aux_values(fp, r[2]))
                        reads.setdefault(key, set()).add((_rel(sim, ws), tn, sigs[tn]))
    def nonzero(vals):
        try:
            return any(abs(float(v)) > 0 for v in vals)
        except ValueError:
            return True                                     # a time-series name: a real source value
    # two readers are two species only when their reactions differ (MST / IST / EST input): variants of one
    # species (a finer run, a tighter closure, a scenario) share the source value on purpose
    shared = [(k, v) for k, v in reads.items() if len({x[2] for x in v}) >= 2 and k[2] and nonzero(k[2])]
    for (pn, aux, vals), who in shared:
        tk = f"chain:aux:{pn.lower()}:{aux.lower()}"
        names = ", ".join(f"{s_}:{m_.lower()}" for s_, m_, _ in sorted(who)[:4])
        shown = ", ".join(vals[:3])
        out["items"].append(_item("chain", f"chain: {len(who)} transport models ({names}) "
                                  f"read the same AUX {aux} of {pn} (values {shown}): every species then "
                                  "gets the same source concentration -> WARN: give each species its own aux column "
                                  "(aux=['PCE', 'TCE', ...], each SSM row its own name; reactive section 1), or answer "
                                  f"in trace.json: \"{tk}\": \"<why the species share this source value>\"",
                                  [(tk, "<why the species share this source value>")]))
    for (s1, p1, g1), (s2, p2, g2) in zip(passes, passes[1:]):
        if p1 != p2 and g1 != g2:                           # passes of different species on different flow fields
            c1, c2 = collections.Counter(p1), collections.Counter(p2)
            tk = f"chain:gwf:{_rel(s1, ws)}|{_rel(s2, ws)}"
            o1 = ", ".join(f"{x[:-1]} x{n}" for x, n in sorted((c1 - c2).items())) or "-"
            o2 = ", ".join(f"{x[:-1]} x{n}" for x, n in sorted((c2 - c1).items())) or "-"
            out["items"].append(_item("chain", f"chain: the flow models of the transport passes {_rel(s1, ws)} and "
                                      f"{_rel(s2, ws)} differ (packages only in the first: {o1}; "
                                      f"only in the second: {o2}): sequential passes "
                                      "of one chain must share one flow field -> FAIL: rebuild the passes on the same "
                                      "GWF, or if the request asks for different flow scenarios, answer in trace.json: "
                                      f"\"{tk}\": \"<the scenarios the request names>\"",
                                      [(tk, "<the flow scenarios the request names>")]))
    if passes or reads:
        out["line"] = (f"species chains: {len(passes)} simulation(s) with flow + transport among the answer sources, "
                       f"{len(out['items'])} flagged")
    return out


# ------------------------------------------------------------------------------------------------ 7-8. physics, placement
LINE_RE = re.compile(r"^\[(FAIL|WARN|INFO|SKIP)\] (\S+) (\S*): (.*)$", re.S)
PP_NAME = {"physics": "physics", "placement": "placement (results)"}
PP_ASK = {
    "WARN": "WARN not answered: fix it, or, if the model is right, answer in trace.json: \"{key}\": \"<one-line reason>\"",
    "FAIL": "FAIL (--physics-fails warn: blocks until fixed or answered): fix it, or, if the model is right, answer in "
            "trace.json: \"{key}\": \"<why the model is right>\"",
}


def _pp_tool_version() -> str:
    h = hashlib.sha1()
    for f in PP_TOOLS:
        try:
            h.update((TOOLS / f).read_bytes())
        except OSError:
            pass
    return h.hexdigest()[:12]


def _out_stamp(C, sim: Path) -> list:
    """(mfsim.lst, mtime_ns, size) of sim and of the simulations whose output it reads (FMI): the output physics and
    placement read changes only with a new run."""
    dirs = [sim]
    try:
        L = C.read_layout(sim)
        for f in L.missing:
            d = (sim / f).parent
            if (d / "mfsim.nam").is_file() and d.resolve() != sim.resolve():
                dirs.append(d)
    except Exception:  # noqa: BLE001
        pass
    out = []
    for d in dict.fromkeys(dirs):
        try:
            st = (d / "mfsim.lst").stat()
            out.append([os.path.relpath(d, sim), st.st_mtime_ns, st.st_size])
        except OSError:
            out.append([os.path.relpath(d, sim), 0, 0])
    return out


def _pp_worker(spec_file: str) -> int:
    """finish_gate.py --pp-worker SPEC.json (started by pp_check; killed at its deadline): physics.py and placement.py
    per simulation, the species comparison over all of them, one JSON line per finished task in SPEC["out"]."""
    spec = json.loads(Path(spec_file).read_text())
    ws, deadline, tasks = Path(spec["ws"]), float(spec["deadline"]), spec["tasks"]
    if str(TOOLS) not in sys.path:
        sys.path.insert(0, str(TOOLS))
    import audit_defaults as AD
    import physics as PH
    loaded = {}
    for i, (tool, rel) in enumerate(tasks):
        t0 = time.time()
        rec = {"tool": tool, "sim": rel}
        try:
            if tool == "physics":
                rec["lines"] = PH.check_sim(ws / rel)[0]
            elif tool == "placement":
                import placement as PL
                n_left = sum(1 for t, _ in tasks[i:] if t == "placement")
                share = max(deadline - time.time(), 0.0) / max(n_left, 1)
                budget = max(min(float(spec["rerun_max"]), RERUN_FRACTION * share), 5.0)
                rep, sim = PL.check_sim(ws / rel, True, budget)
                if sim is not None:
                    loaded[rel] = sim
                rec["lines"], rec["budget_s"] = rep.text_lines(), round(budget, 1)
            else:                                               # species: all answer sources together
                import placement as PL
                entries = []
                for r2 in spec["sources"]:
                    sim = loaded.get(r2) or AD.load_sim(ws / r2)
                    entries += PL.species_entries(sim, ws / r2)
                rep = PH.Report()
                PL.check_species(rep, entries)
                rec["lines"] = rep.text_lines()
        except Exception as e:  # noqa: BLE001   (a broken tool must not block the solver)
            rec["lines"] = [f"[SKIP] {tool} {Path(rel).name}: check stopped: {type(e).__name__}: {_cut(str(e), 200)}"]
            rec["error"] = True
        rec["seconds"] = round(time.time() - t0, 2)
        with open(spec["out"], "a") as fo:
            fo.write(json.dumps(rec, default=str) + "\n")
    return 0


def _pp_items(tool: str, rel: str, lines: list, answers: dict, physics_fails: str) -> tuple[list, list, int, int]:
    """(items, notes, n FAIL, n WARN) of one simulation's physics / placement lines: one item per check, keyed
    "<prefix>:<check>:<sim folder>"."""
    groups, items, notes = {}, [], []
    for l in lines:
        m = LINE_RE.match(l)
        tag, chk, where, text = m.groups() if m else (_tag(l), "other", "", l)
        if tag in ("FAIL", "WARN"):
            groups.setdefault(chk, []).append((tag, where, text))
    nf = sum(t == "FAIL" for g in groups.values() for t, _, _ in g)
    nw = sum(t == "WARN" for g in groups.values() for t, _, _ in g)
    for chk, ls in groups.items():
        key = f"{PP_PREFIX[tool]}:{chk}:{rel}"
        cnc = [x for x in ls if "FIXED by CNC/CTP" in x[2]] if tool == "placement" and _CNC_CARRIES[0] else []
        if cnc:
            # candidate "cnc" (v2.7, skill gap G7, step 2b ETR03): the request says the entering water carries the
            # value, so a first-type CNC / CTP on the inflow cells is a fix-only FAIL (no trace.json release)
            _, where, text = cnc[0]
            items.append(_item(tool, f"{PP_NAME[tool]} {rel}: [FAIL] {chk} {where}: {_cut(text, 280)} -> FAIL (the "
                               "request says the entering water carries this value: an inflow boundary with an "
                               "auxiliary + SSM AUX, the gwt template's chd_aux mode; fix only)", fix_only=True,
                               order=0))
            ls = [x for x in ls if x not in cnc]
            if not ls:
                continue
        fl = [x for x in ls if x[0] == "FAIL"]
        tag, where, text = (fl or ls)[0]
        body = (f"{PP_NAME[tool]} {rel}: [{tag}] {chk} {where}: {_cut(text, 280)}"
                + (f" (+{len(ls) - 1} more line(s) of {chk})" if len(ls) > 1 else ""))
        if fl and physics_fails == "block":
            items.append(_item(tool, body + " -> FAIL: fix it", fix_only=True, order=0))
            continue
        a = _answered(answers, key)
        if a:
            notes.append(f"{key} answered in {TRACE_FILE}: {_cut(a, 150)}")
            continue
        items.append(_item(tool, body + " -> " + PP_ASK["FAIL" if fl else "WARN"].format(key=key),
                           [(key, "<why the model is right as it is>" if fl else "<one-line reason>")]))
    return items, notes, nf, nw


def pp_check(ws: Path, sims: list, clock: Clock, answers: dict, physics_fails: str = "block", progress=None) -> dict:
    """physics.py (7) and placement.py (8) on the answer sources that ended normally, in a worker process stopped at
    the time budget, cached per simulation as the convergence test. {"lines", "notes", "items", "tested", "cached"}"""
    r = {"lines": [], "notes": [], "items": [], "tested": 0, "cached": 0}
    if not sims:
        r["lines"].append("physics / placement: not checked (no answer-source simulation ended normally)")
        return r
    try:
        if str(TOOLS) not in sys.path:
            sys.path.insert(0, str(TOOLS))
        import converge as C
        import physics as PH
    except Exception as e:  # noqa: BLE001
        r["lines"].append(f"physics / placement: not checked (tools unavailable: {type(e).__name__}: {e})")
        return r
    cache = _load_cache(ws)
    sec = {t: cache.setdefault(t, {}) for t in ("physics", "placement")}
    tool = _pp_tool_version()
    avail = min(PP_MAX_S, PP_SHARE * (clock.left() - CONVERGE_MARGIN_S))
    rels = [_rel(s, ws) for s in sims]
    stamp = {rel: {"sig": json.dumps(signature(s)), "inputs": inputs_hash(C, s), "out": _out_stamp(C, s), "tool": tool}
             for s, rel in zip(sims, rels)}
    results, todo = {}, []
    for t in ("physics", "placement"):                  # cheap first: physics of every simulation, then placement
        for rel in rels:
            st, e = stamp[rel], sec[t].get(rel)
            hit = bool(st["inputs"] and e and all(e.get(k) == st[k] for k in ("sig", "inputs", "out", "tool")))
            # a placement result whose rerun was cut short is redone only with clearly more time (as convergence)
            if hit and e.get("limited") and e.get("budget_s", 0.0) < RERUN_MAX_S \
                    and avail / len(rels) > 1.5 * e.get("budget_s", 0.0) / RERUN_FRACTION + 1.0:
                hit = False
            if hit:
                results[(t, rel)] = (e, True)
            else:
                todo.append([t, rel])
    sp_key = hashlib.sha1(json.dumps([[rel, stamp[rel]] for rel in sorted(rels)]).encode()).hexdigest()
    sp = cache.get("species") if isinstance(cache.get("species"), dict) else {}
    if sp.get("key") == sp_key and all(stamp[rel]["inputs"] for rel in rels):
        results[("species", "ws")] = (sp, True)
    else:
        todo.append(["species", "ws"])
    left_out = []
    if todo and avail < MIN_PP_S:
        left_out = todo
        r["notes"].append(f"physics / placement: {len(todo)} check(s) not run: the finish check's time budget is used "
                          f"up ({clock.used():.0f} of {clock.budget:.0f} s); run python skills_v2/tools/physics.py and "
                          "placement.py on WS yourself")
    elif todo:
        tmp = Path(tempfile.mkdtemp(prefix="finish_gate_pp_"))
        try:
            spec = {"ws": str(ws), "tasks": todo, "sources": rels, "deadline": time.time() + avail - 3.0,
                    "rerun_max": RERUN_MAX_S, "out": str(tmp / "out.jsonl")}
            (tmp / "spec.json").write_text(json.dumps(spec))
            if progress:
                progress(f"finish_gate: physics and placement checks of {', '.join(rels)} (up to {avail:.0f} s; cached "
                         "for later calls) ...")
            rc, out = run_tool([sys.executable, str(Path(__file__).resolve()), "--pp-worker", str(tmp / "spec.json")],
                               avail, env={"TMPDIR": str(tmp)})
            recs = {}
            try:
                for l in (tmp / "out.jsonl").read_text().splitlines():
                    d = json.loads(l)
                    recs[(d["tool"], d["sim"])] = d
            except (OSError, json.JSONDecodeError):
                pass
            if rc not in (0, None) and not recs:
                r["notes"].append(f"physics / placement: not checked (the worker stopped: {_cut(out, 200)})")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        for t, rel in todo:
            d = recs.get((t, rel))
            if d is None:
                left_out.append([t, rel])
                continue
            e = {"lines": d["lines"], "seconds": d["seconds"], "t": time.time()}
            if t == "species":
                e["key"] = sp_key
                if not d.get("error"):
                    cache["species"] = e
            else:
                e.update(stamp[rel], budget_s=d.get("budget_s", 0.0),
                         limited=any(l.startswith("[SKIP]") and "time budget" in l for l in d["lines"]))
                if stamp[rel]["inputs"] and not d.get("error"):
                    sec[t][rel] = e
            results[(t, rel)] = (e, False)
        _save_cache(ws, cache)
        if left_out:
            r["notes"].append(f"physics / placement: not checked within the time budget ({avail:.0f} s): "
                              + ", ".join(f"{t} {rel}" for t, rel in left_out[:6])
                              + "; run python skills_v2/tools/physics.py / placement.py on WS yourself")
    for t in ("physics", "placement"):
        for rel in rels:
            if (t, rel) not in results:
                r["lines"].append(f"{PP_NAME[t]} {rel}: not checked (time budget)")
                continue
            e, cached = results[(t, rel)]
            its, notes, nf, nw = _pp_items(t, rel, e["lines"], answers, physics_fails)
            r["items"] += its
            r["notes"] += notes
            how = "cached: model and output unchanged" if cached else f"{e.get('seconds', 0):.0f} s"
            lim = ("; inflow split not determined: its rerun was cut short by the time budget"
                   if t == "placement" and e.get("limited") else "")
            r["lines"].append(f"{PP_NAME[t]} {rel}: " + (f"{nf} FAIL, {nw} WARN" if nf or nw else "ok") + f" ({how}{lim})")
            r["tested"] += not cached
            r["cached"] += cached
    if ("species", "ws") in results:
        its, notes, nf, nw = _pp_items("placement", "ws", results[("species", "ws")][0]["lines"], answers,
                                       physics_fails)
        r["items"] += its
        r["notes"] += notes
        if nf or nw:
            r["lines"].append(f"{PP_NAME['placement']} species over the answer sources: {nf} FAIL, {nw} WARN")
    rep = PH.Report()                                     # the answer part of the drawdown check (not cached)
    try:
        PH.answer_drawdown(rep, ws)
    except Exception:  # noqa: BLE001
        pass
    its, notes, _, _ = _pp_items("physics", "answer.json", rep.text_lines(), answers, physics_fails)
    r["items"] += its
    r["notes"] += notes
    return r


# ------------------------------------------------------------------------------------------------ 9-11. statements
FEATURE_RE = re.compile(
    r"\b(wells?|wellfield|boreholes?|galler(?:y|ies)|rivers?|streams?|creeks?|canals?|channels?|drains?|ditch(?:es)?|"
    r"trench(?:es)?|lakes?|ponds?|reservoirs?|basins?|pits?|lagoons?|springs?|inlet|outlet|"
    r"(?:west|east|north|south|left|right|inland|upstream|downstream)(?:ern)?\s+(?:boundary|boundaries|edges?|sides?|"
    r"columns?|faces?|ends?)|(?:constant|specified|fixed)[- ]heads?|sources?|spills?|leaks?|landfills?|barriers?|"
    r"faults?|(?:slurry |cutoff )?walls?|zones?|(?:observation|monitoring) (?:wells?|points?)|piezometers?)\b", re.I)
ESTIMATE_SCHEMA = '{"<key>": {"estimate": <number in the key\'s unit>, "method": "<how>", "inputs": {"<name>": "<value>"}}}'
PLACEMENT_SCHEMA = '{"features": [{"name", "request", "location", "package", "cells", "values"}]}'


def request_features(text: str | None) -> list[str]:
    """Words of the request that name a placed feature (a hint for the solver; whether placement.json is needed is
    the solver's call, answered in trace.json when the request places none). The same as
    statement_util.request_features (answer.py's placement.json template uses that one)."""
    if not text:
        return []
    body = re.split(r"\n-{3,}\s*\n", text)[0]
    return list(dict.fromkeys(" ".join(m.group(1).lower().split()) for m in FEATURE_RE.finditer(body)))


def _tool_items(check: str, res: dict, answers: dict, missing_as_statement: bool = False) -> tuple[list, list, list]:
    """(items, notes, missing keys) of a statement tool's result items (provenance / estimate / placement_statement).
    A tool's [ERROR] item (it failed on one entry: a toolkit bug) is a note here; statement_check lists it as a
    non-blocking WARN."""
    items, notes, missing = [], [], []
    for x in res.get("items", []):
        tag, msg = x.get("tag"), str(x.get("message", ""))
        if tag == "FAIL":
            items.append(_item(check, f"{check}: {_cut(msg, 320)} -> FAIL: fix it", fix_only=True, order=0))
        elif tag == "WARN":
            if missing_as_statement and x.get("aspect") == "missing":
                missing.append(x.get("key"))
                continue
            tk = x.get("trace_key") or f"{check}:{x.get('aspect', '')}:{x.get('key', '')}"
            head, _, tail = msg.rpartition(" -> ")       # the tool's own trace.json advice is replaced below
            body = head if head and "trace.json" in tail else msg
            items.append(_item(check, f"{check}: {_cut(body, 300)} -> WARN not answered: fix it, or answer in "
                               f"trace.json: \"{tk}\": \"<one-line reason>\"", [(tk, "<one-line reason>")]))
        elif tag == "INFO" and x.get("answer"):
            notes.append(_cut(f"{check}: {msg}", 200))
    return items, notes, missing


PRT_TIMEOUT_RE = re.compile(r"check_all \[FAIL\] no particle stopped at simulation end \(istatus 10\)")
TOOL_FILE = {"estimate": "estimate_check.py", "placement": "placement_statement.py", "provenance": "provenance.py"}


def estimate_order(ws: Path, est_f: Path | None, prov_file: Path | None, keys: list) -> dict:
    """Was the estimate.json in use written before the first answer reading, and are its estimates unchanged since?
    answer.py notes with each reading (and note_provenance with each hand entry) the estimate.json files present
    then and a hash of their estimates ("estimate_seen"); the earliest reading of the answer keys' provenance
    entries is compared with est_f now. Information only: never blocks, never changes a verdict (v2.6.2).
    {"status": "before" | "after" | "not determined" | "no estimate.json", "changed": bool | None,
    "first_reading": time, "line"}"""
    out = {"status": "not determined", "changed": None, "first_reading": None, "estimate_file": "", "line": ""}
    if est_f is None:
        out.update(status="no estimate.json", line="estimate.json: none, order not recorded")
        return out
    out["estimate_file"] = _rel(est_f, ws)
    pf = prov_file if prov_file else (ws / PROV_FILE if (ws / PROV_FILE).is_file() else None)
    d = _load_json(pf) if pf else None
    ents = d.get("keys") if isinstance(d, dict) and isinstance(d.get("keys"), dict) else {}
    try:
        ans = json.loads((ws / "answer.json").read_text())
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        ans = {}
    klist = list(keys) or [k for k, v in (ans.items() if isinstance(ans, dict) else [])
                           if isinstance(v, (int, float)) and not isinstance(v, bool)]
    cands = []                                  # (time, estimate_seen or None, folder its paths start from)
    for k in klist:
        e = ents.get(k)
        if not isinstance(e, dict):
            continue
        if e.get("auto") is False and e.get("written"):          # a hand entry: noted after its reads
            cands.append((str(e["written"]), e.get("estimate_seen"), pf.parent))
        for rd in (e.get("readings") or {}).values() if isinstance(e.get("readings"), dict) else []:
            if isinstance(rd, dict) and rd.get("made"):
                w = Path(rd["ws"]) if rd.get("ws") else Path(".")
                cands.append((str(rd["made"]), rd.get("estimate_seen"), w if w.is_absolute() else pf.parent / w))
    if not cands:
        out["line"] = ("estimate.json: order not determined (no answer reading with a time in the provenance)")
        return out
    t, seen, base = min(cands, key=lambda c: c[0])
    out["first_reading"] = t
    if not isinstance(seen, list):
        out["line"] = (f"estimate.json: order not determined (the first answer reading, {t}, was recorded without "
                       "the estimate files present: an answer.py older than v2.6.2, or a hand entry)")
        return out
    try:
        import answer as A
        now = A.estimates_hash(est_f)
    except Exception as e:  # noqa: BLE001   (information only)
        out["line"] = f"estimate.json: order not determined ({type(e).__name__}: {_cut(str(e), 80)})"
        return out
    target = est_f.resolve()
    hit = next((x for x in seen if isinstance(x, dict) and x.get("path")
                and (Path(base) / x["path"]).resolve() == target), None)
    if hit is None:
        out["status"] = "after"
        out["line"] = (f"estimate.json: written after the first reading ({t})"
                       + (f"; {', '.join(str(x.get('path')) for x in seen[:2])} existed then" if seen else ""))
    else:
        out["status"] = "before"
        out["changed"] = hit.get("hash") != now
        out["line"] = (f"estimate.json: written before the first reading ({t}), "
                       + ("its estimates changed since" if out["changed"] else "unchanged"))
    return out


ESTIMATE_BAND = 3.0              # model / independent estimate outside [1/3, 3] -> WARN estimate:<key> (as v2.6)
ESTIMATOR_TIMEOUT_S = 120.0      # the independent estimator's call (it runs beside checks 2-8)


def start_estimator(ws: Path, keys: list, req: Path, clock: Clock, mode: str | None, model: str | None) -> dict | None:
    """Start the independent estimator (estimator.py) in a thread at the start of the gate: it needs only the request
    text and the key names. {"thread", "box", "keys"}; None without a request or keys."""
    try:
        text = req.read_text(errors="replace") if req.is_file() else None
    except OSError:
        text = None
    ks = list(keys)
    if not ks:
        try:
            a = json.loads((ws / "answer.json").read_text())
            ks = [k for k, v in a.items() if isinstance(v, (int, float)) and not isinstance(v, bool)]
        except (OSError, json.JSONDecodeError, UnicodeDecodeError, AttributeError):
            ks = []
    if not text or not ks:
        return None
    box = {}

    def work():
        try:
            if str(TOOLS) not in sys.path:
                sys.path.insert(0, str(TOOLS))
            import estimator as ES
            box["res"] = ES.get(ws, text, ks, model, mode, timeout=max(min(ESTIMATOR_TIMEOUT_S, clock.left() - 60.0),
                                                                     20.0))
        except Exception as e:  # noqa: BLE001   (never blocks)
            box["res"] = {"source": "unavailable", "error": f"{type(e).__name__}: {e}", "estimates": {}}
    th = threading.Thread(target=work, daemon=True)
    th.start()
    return {"thread": th, "box": box, "keys": ks}


def estimator_items(ws: Path, keys: list, job: dict | None, answers: dict, band: float = ESTIMATE_BAND) -> dict:
    """Check 11 (v2.7): answer.json against the independent estimator. Outside the band (estimate_check.compare: x3,
    relative_to / abs_tol when the estimator gives them) -> an answerable item "estimate:<key>" naming the estimate and
    its method; a key without an estimate -> a note; no estimate at all (no request, a failed call) -> INFO only."""
    out = {"line": "", "items": [], "notes": [], "report": {}}
    if job is None:
        out["line"] = "estimate: not available (no request or no answer keys) (INFO)"
        out["report"] = {"source": "none"}
        return out
    th = job["thread"]
    th.join(max(0.0, 30.0))                      # it started with the gate: normally done by now
    res = job["box"].get("res") if not th.is_alive() else None
    if res is None:
        out["line"] = "estimate: not available (the independent estimator did not answer in time) (INFO)"
        out["report"] = {"source": "unavailable", "error": "not finished"}
        return out
    rep = {k: res.get(k) for k in ("source", "model", "cost_usd", "seconds", "error", "hash")}
    est = res.get("estimates") or {}
    if res.get("source") in ("off",):
        out["line"] = "estimate: off (independent estimator switched off)"
        out["report"] = rep
        return out
    if not est:
        out["line"] = f"estimate: not available ({_cut(res.get('error') or 'no estimates', 160)}) (INFO, never blocking)"
        out["report"] = rep
        return out
    try:
        ans = json.loads((ws / "answer.json").read_text())
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        ans = {}
    if str(TOOLS) not in sys.path:
        sys.path.insert(0, str(TOOLS))
    import estimate_check as EC
    ok_n, flagged, nulls = 0, [], []
    for k in job["keys"]:
        v = ans.get(k) if isinstance(ans, dict) else None
        if not isinstance(v, (int, float)) or isinstance(v, bool):
            continue
        e = est.get(k) or {}
        x = e.get("estimate")
        meth = " ".join(str(e.get("method") or e.get("why") or "").split())
        if not isinstance(x, (int, float)):
            nulls.append(k)
            out["notes"].append(f"estimate: {k}: no independent estimate ({_cut(meth or 'none given', 120)})")
            continue
        ref = EC._num(e.get("relative_to")) or 0.0
        at = EC._num(e.get("abs_tol")) or 0.0
        if float(x) == ref and not at:            # "no change" (or zero): a x3 band around zero is empty
            nulls.append(k)
            out["notes"].append(f"estimate: {k}: the independent estimate is no change ({float(x):.6g}"
                                f"{' = the baseline' if ref else ''}): not compared ({_cut(meth, 100)})")
            continue
        ok, how = EC.compare(float(v), float(x), band, ref, at)
        if ok:
            ok_n += 1
            continue
        tk = f"estimate:{k}"
        flagged.append(k)
        a = _answered(answers, tk)
        if a:
            out["notes"].append(_cut(f"estimate: {k}: outside the band, answered in {TRACE_FILE}: {a}", 200))
            continue
        out["items"].append(_item("estimate", f"estimate: {k}: model {float(v):.6g}, independent estimate "
                                  f"{float(x):.6g} ({_cut(meth, 140)}): {how} -> WARN not answered: the estimate is a "
                                  "rough hand calculation by another model and can itself be wrong. Check the model "
                                  "(and the unit); change it only for a real error you can name, never to move the "
                                  f"answer toward the estimate; else answer in trace.json: \"{tk}\": \"<why the model is "
                                  "right>\"", [(tk, "<why the model is right and the rough estimate is not>")]))
    rep.update(flagged=flagged, nulls=nulls, within=ok_n)
    src = {"cache": "cached", "shared cache": "cached", "call": "called"}.get(res.get("source"), res.get("source"))
    cost = f", ${res['cost_usd']:.3f}" if isinstance(res.get("cost_usd"), (int, float)) else ""
    sec = f", {res['seconds']:.0f} s" if isinstance(res.get("seconds"), (int, float)) else ""
    out["line"] = (f"estimate (independent estimator {res.get('model')}, {src}{sec}{cost}): {ok_n + len(flagged)} "
                   f"key(s) compared: {ok_n} within the band, {len(flagged)} outside"
                   + (f", {len(nulls)} without an estimate (INFO)" if nulls else ""))
    out["report"] = rep
    return out


def statement_check(ws: Path, keys: list, req: Path, clock: Clock, answers: dict, statements: str = "require",
                    files: dict | None = None, sources=None) -> dict:
    """estimate_check.py (11), placement_statement.py (10) and provenance.py (9) on the solver's statements, with the
    missing statements as blocking items (statements="require"). files: where the statements are ({"estimate":
    (path, note), "placement": (path, note), "provenance": answer_provenance()}; default WS/<name>); sources: the
    answer-source simulations. A tool that fails (a toolkit bug) never blocks: its error is a WARN line.
    {"lines", "notes", "items", "warns"}"""
    r = {"lines": [], "notes": [], "items": [], "warns": [], "estimate_order": {}}
    req_text = req.read_text(errors="replace") if req.is_file() else None
    files = files or {}
    est_f, est_note = files.get("estimate") or ((ws / "estimate.json", "") if (ws / "estimate.json").is_file()
                                                else (None, ""))
    pl_f, pl_note = files.get("placement") or ((ws / "placement.json", "") if (ws / "placement.json").is_file()
                                               else (None, ""))
    prov = files.get("provenance") or {}
    box = {}
    try:                                        # information only: written before the first reading? (v2.6.2)
        eo = estimate_order(ws, est_f, prov.get("file"), keys)
    except Exception as e:  # noqa: BLE001
        eo = {"status": "not determined", "line": f"estimate.json: order not determined ({type(e).__name__})"}

    def work():
        try:
            if str(TOOLS) not in sys.path:
                sys.path.insert(0, str(TOOLS))
            import placement_statement as PS
            import provenance as P
        except Exception as e:  # noqa: BLE001
            box["import"] = f"{type(e).__name__}: {e}"
            return
        srcs = sorted(sources or [])
        for name, fn in (("placement", lambda: PS.check(ws, file=pl_f, trace=answers, sims=srcs)),
                         ("provenance", lambda: P.check(ws, req_text, keys or None, trace=answers,
                                                        prov_file=prov.get("file")))):
            if name == "placement" and pl_f is None:
                continue
            try:
                box[name] = fn()
            except Exception as e:  # noqa: BLE001   (a broken tool must not block the solver)
                import traceback
                tb = traceback.extract_tb(e.__traceback__)[-1]
                box[name] = {"error": f"{type(e).__name__}: {_cut(str(e), 160)} at {Path(tb.filename).name}:"
                                      f"{tb.lineno}"}
    th = threading.Thread(target=work, daemon=True)
    th.start()
    wait = max(min(STATEMENT_TIMEOUT_S, clock.left() - MIN_CONVERGE_S - MIN_PP_S), MIN_CHECK_S)
    th.join(wait)
    req_ok = statements == "require"

    def unchecked(name):
        if name in box and "error" in box[name]:
            r["warns"].append(f"{name} statement NOT CHECKED: {TOOL_FILE[name]} failed ({box[name]['error']}): a "
                              "toolkit bug, not a problem of your statement (not blocking)")
            return f"NOT CHECKED: {TOOL_FILE[name]} failed ({box[name]['error']}; a toolkit bug, not blocking)"
        why = f"tools unavailable: {box['import']}" if "import" in box else f"did not finish in {wait:.0f} s"
        return f"not checked ({why})"

    def errors(name, res):
        for x in res.get("items", []):
            if x.get("tag") == "ERROR":
                r["warns"].append(f"{name} statement: {_cut(x.get('message', ''), 260)}")

    def where(note):
        return f" ({note})" if note else ""
    looked = ", ".join(_rel(d, ws) for d in statement_dirs(ws, sources)[:-1][:3])
    looked = f" (none next to the answer's simulation either: {looked})" if looked else ""
    # 11. the independent estimator (v2.7: replaces the solver's estimate.json)
    est = files.get("estimator")
    try:
        er = estimator_items(ws, keys, est, answers, band=ESTIMATE_BAND)
    except Exception as e:  # noqa: BLE001   (never blocks)
        er = {"line": f"estimate: not available (comparison failed: {type(e).__name__}: {_cut(str(e), 120)}) (INFO)",
              "items": [], "notes": [], "report": {"error": str(e)}}
    r["lines"].append(er["line"])
    r["items"] += er["items"]
    r["notes"] += er["notes"]
    r["estimator"] = er["report"]
    r["estimate_order"] = eo
    # 10. placement.json
    if pl_f is None:
        tk = "statement:placement"
        feats = request_features(req_text)
        if not req_ok:
            r["lines"].append("placement.json: none (not required: --statements optional)")
        elif _answered(answers, tk):
            r["lines"].append(f"placement.json: none; answered in {TRACE_FILE}")
        else:
            r["lines"].append("placement.json: missing")
            hint = (f" (the request names: {', '.join(feats[:6])})" if feats else "")
            r["items"].append(_item("statement", f"statement: no WS/placement.json{looked}{hint}: one entry per "
                                    "feature the request places (well, boundary side, river or drain line, source, "
                                    f"barrier, zone, observation point): {PLACEMENT_SCHEMA} (format: skills_v2/tools/"
                                    "placement_statement.py; examples: docs/agent_guide.md); if the request places "
                                    f"no feature, answer in trace.json: \"{tk}\": \"the request places no features\"",
                                    [(tk, "<the request places no features>")], order=2))
    elif "placement" in box and "error" not in box["placement"]:
        res = box["placement"]
        its, nts, _ = _tool_items("placement", res, answers)
        r["items"] += its
        r["notes"] += nts
        errors("placement", res)
        unf = res.get("unfilled") or []
        tk = "statement:placement"
        if unf and req_ok and not _answered(answers, tk):
            # v2.7: entries of answer.py's template left unfilled are a missing statement
            r["items"].append(_item("statement", f"statement: placement.json{where(pl_note)} has {len(unf)} unfilled "
                                    f"template entr{'y' if len(unf) == 1 else 'ies'} ({', '.join(unf[:6])}): fill "
                                    "\"location\" and \"package\" (and \"values\") for every feature the request "
                                    "places and delete the entries of words that place nothing (format: "
                                    "skills_v2/tools/placement_statement.py); if the request places no feature, answer "
                                    f"in trace.json: \"{tk}\": \"the request places no features\"",
                                    [(tk, "<the request places no features>")], order=2))
        elif unf:
            r["notes"].append(f"placement.json: {len(unf)} unfilled template entr{'y' if len(unf) == 1 else 'ies'} "
                              + (f"(answered in {TRACE_FILE})" if req_ok else "(not required: --statements optional)"))
        nerr = sum(1 for x in res.get("items", []) if x.get("tag") == "ERROR")
        nnc = len({x.get("key") for x in res.get("items", []) if x.get("aspect") == "not checked"})
        r["lines"].append(f"placement.json{where(pl_note)}: {len(res.get('features', {}))} feature(s), {len(its)} "
                          "flagged" + (f", {nnc} not checked (the tool cannot read them: INFO)" if nnc else "")
                          + (f", {nerr} NOT CHECKED (toolkit error, see WARN)" if nerr else ""))
    else:
        r["lines"].append(f"placement.json{where(pl_note)}: {unchecked('placement')}")
    # 9. provenance of the answers
    if "provenance" in box and "error" not in box["provenance"]:
        res = box["provenance"]
        if any(x.get("tag") == "SKIP" for x in res.get("items", [])):
            r["lines"].append("provenance: not checked (no readable answer.json)")
        else:
            its, nts, missing = _tool_items("provenance", res, answers, missing_as_statement=True)
            r["items"] += its
            r["notes"] += nts
            errors("provenance", res)
            ks = res.get("keys", {})
            nfix = sum(1 for x in its if x["fix_only"])
            pf = prov.get("file")
            r["lines"].append(f"provenance" + (f" ({_rel(pf, ws)})" if pf and pf.parent != ws else "")
                              + f": {len(ks)} key(s): "
                              f"{sum(1 for v in ks.values() if v.get('status') == 'ok')} re-read equal, {nfix} FAIL, "
                              f"{len(its) - nfix} flagged, {len(missing)} without provenance")
            if missing and req_ok:
                tks = [f"provenance:missing:{k}" for k in missing]
                r["items"].append(_item("statement", f"statement: no provenance for {', '.join(missing)}: read each "
                                        "answer with skills_v2/tools/answer.py and write answer.json with "
                                        "write_answer (provenance is recorded automatically); for a value read by "
                                        "other code, describe the read with answer.note_provenance(ws, key, reads) "
                                        "(format: answer.py docstring)",
                                        [(k, "<why this answer has no provenance>") for k in tks], order=2))
            elif missing:
                r["notes"].append(f"provenance: no provenance for {', '.join(missing)} (not required: --statements "
                                  "optional)")
    else:
        r["lines"].append(f"provenance: {unchecked('provenance')}")
    return r


# ------------------------------------------------------------------------------------------------ 6. silent options
def silent_check(ws: Path, sims: list, max_lines: int = MAX_NOTES) -> list:
    """Up to max_lines [INFO] lines of silent_notes on the answer sources, strongest first."""
    try:
        if str(TOOLS) not in sys.path:
            sys.path.insert(0, str(TOOLS))
        import silent_notes as SN
        table = SN.load_table()
        if table is None:
            return []
        found = {}
        for s in sims:
            for d in SN.collect(s, table):
                k = (d["component"], d["option"], d["present"], d["value"])
                if k not in found or d["score"] > found[k][0]["score"]:
                    found[k] = (d, s)
    except Exception as e:  # noqa: BLE001
        return [f"[INFO] silent options: not read ({type(e).__name__}: {_cut(str(e), 120)})"]
    items = sorted(found.values(), key=lambda x: -x[0]["score"])
    out = []
    for d, s in items[:max_lines]:
        rel = _rel(s, ws)
        where = d["files"][0] if rel == "." else f"{rel}/{d['files'][0]}"
        out.append(_cut(f"[INFO] silent option {d['component']} ({where}): {d['text']}", 260))
    if len(items) > max_lines:
        out.append(f"[INFO] {len(items) - max_lines} weaker silent-option notes: python skills_v2/tools/silent_notes.py "
                   f"{ws}")
    return out


def ablated() -> set:
    """The parts of the check removed for the ablation study of v2.7.1: $FINISH_GATE_ABLATE, a comma list of
    ABLATE_PARTS (estimator: check 11 off; statements: --statements optional; physics: physics.py and placement.py
    not run; convergence: --converge-budget-s 0; request: trace_request not run, the estimator still gets the
    request). Unset or empty, as in every normal use: nothing is removed. An unknown name stops the check, so a
    mistyped setting cannot run as the full check."""
    names = {n.strip() for n in os.environ.get(ABLATE_ENV, "").split(",") if n.strip()}
    bad = names - set(ABLATE_PARTS)
    if bad:
        raise SystemExit(f"finish_gate: unknown {ABLATE_ENV} part(s) {sorted(bad)}; known: {', '.join(ABLATE_PARTS)}")
    return names


def gate(ws: Path, keys: list[str], max_sims: int, jobs: int, timeout: float, transcript: Path | None,
         checks: bool = True, session: str = "block", request: Path | None = None, converge_budget_s: float = 300.0,
         gate_budget_s: float = 840.0, progress=None, physics_fails: str = "block",
         statements: str = "require", report: dict | None = None, estimator: str | None = None,
         estimator_model: str | None = None) -> tuple[bool, str]:
    """Run the finish check; (passed, text). estimator / estimator_model: the independent estimator's mode (on, off,
    cache; default $FINISH_GATE_ESTIMATOR or on) and model. report: a dict filled with the verdict, every blocking line and item
    (also those the text does not list) and the trace.json keys (for --json)."""
    clock = Clock(gate_budget_s)
    lines, fails, warns = [f"finish_gate {ws}"], [], []
    af, aw, summ = check_answer(ws, keys)
    lines.append(f"  answer.json: {'OK' if not af else 'FAIL'} ({summ})")
    req = request or ws / REQUEST_FILE
    if request is None and not req.is_file():               # a manual call on a model folder: the task folder's
        up = find_up(ws, REQUEST_FILE)                      # request, as the Stop hook reads it
        if up is not None:
            req = up
            lines.append(f"  note: {REQUEST_FILE} found in {up.parent}, {len(ws.relative_to(up.parent).parts)} "
                         "folder(s) above WS: the Stop hook checks that folder; WS is the working directory of the "
                         "request (where answer.json goes), not the model folder")
            if af and summ == "missing" and (up.parent / "answer.json").is_file():
                af[0] += f" ({up.parent / 'answer.json'} exists: run finish_gate.py {up.parent})"
    fails += af
    warns += aw
    est_job = start_estimator(ws, keys, req, clock, estimator, estimator_model) if checks else None
    sims = find_sims(ws)
    calls = session_calls(transcript, ws) if transcript is not None and session != "off" else []
    pass_args = session_pass_args(calls, intent_only=session != "block")
    covered = set()
    chosen, source, res = [], set(), []
    prt_timeouts = []                                 # (sim, check_all istatus-10 line) of the answer sources
    prov = {"file": None, "sources": [], "complete": False, "line": ""}
    if checks:
        if not sims:
            fails.append("no simulation (mfsim.nam) under WS: the answer must come from an MF6 run")
        try:
            prov = answer_provenance(ws, sims, keys)
        except Exception as e:  # noqa: BLE001   (a broken check must not block: today's rule)
            lines.append(f"  note: answer provenance not read ({type(e).__name__}: {_cut(str(e), 120)})")
        chosen, source = choose_sims(ws, sims, max_sims, prov)
        if prov.get("sources"):
            lines.append(f"  answer sources from {prov['line']}" + ("" if prov.get("complete") else
                                                                    "; the other keys: the most recent runs"))
        if len(sims) > len(chosen):
            lines.append(f"  {len(sims)} simulations: checking the {len(chosen)} most recently run"
                         + (" and the answer sources" if prov.get("sources") else ""))
        with ThreadPoolExecutor(max_workers=min(len(chosen), 2) or 1) as ex:
            res = list(ex.map(lambda s: check_sim(s, ws, timeout, clock), chosen))
        # check_all once per target folder (a gwf/ + prt/ pair is checked from its parent), on runs that ended well
        targets = {}
        for sim, r in zip(chosen, res):
            if r["ran"]:
                targets.setdefault(check_target(sim), []).append(sim)
        with ThreadPoolExecutor(max_workers=min(len(targets), 2) or 1) as ex:
            cres = dict(zip(targets, ex.map(lambda t: check_all_on(
                t, ws, jobs, timeout, pass_args.get(str(t.resolve()), []), clock), targets)))
        if session == "block":                    # the gate's check_all already ran the session's full options
            covered = {str(t.resolve()) for t in targets} & set(pass_args)
        for tgt, cr in cres.items():
            members = targets[tgt]
            for sim, r in zip(chosen, res):
                if sim == members[0]:
                    r["fails"] += cr["fails"]
                    r["warns"] += cr["warns"]
                    r["notes"] += cr["notes"]
        for sim, r in zip(chosen, res):
            if sim in source:                     # v2.6.3: PRT istatus 10 is answerable (see PRT_TIMEOUT_RE)
                pt = [(f.split(": check_all ", 1)[0], f) for f in r["fails"] if PRT_TIMEOUT_RE.search(f)]
                prt_timeouts += pt
                r["fails"] = [f for f in r["fails"] if not PRT_TIMEOUT_RE.search(f)]
            else:
                pt = []
            src = sim in source
            st = "FAIL" if r["fails"] or pt else "ok"
            lines.append(f"  sim {r['sim']}{' (answer source)' if src else ' (side run: its FAILs do not block)'}: "
                         f"{st} ({len(r['fails']) + len(pt)} FAIL, {len(r['warns'])} WARN)")
            if src:
                fails += r["fails"]
            else:
                warns += [f"side run {f}" for f in r["fails"]]
            warns += r["warns"]
            lines += [f"    note: {n}" for n in r["notes"]]
    if calls:
        sf, sn = session_check_fails(calls, timeout, covered, clock=clock)
        lines.append(f"  session checks: {'ok' if not sf else f'{len(sf)} check(s) still FAIL when rerun'}"
                     + ("" if session == "block" or not sf else " (listed as WARN: --session-fails warn)"))
        lines += [f"    note: {n}" for n in sn]
        if session == "block":
            fails += sf
        else:
            warns = sf + warns
    # 4-11 on the answer sources that ended normally: request, silent options, the solver's statements (9-11),
    # physics and placement (7-8), convergence (the slow one last)
    req_warns, todo, notes, items = [], [], [], []
    st_order, est_report = {}, {}
    if checks:
        sdirs = statement_dirs(ws, source)                  # WS, and next to the answer's simulation
        answers, problems, tused = read_traces(ws, sdirs)
        for p in reversed(problems):
            warns.insert(0, p)
        if tused:
            lines.append(f"  {TRACE_FILE}: WS and " + ", ".join(_rel(f, ws) for f in tused[:3])
                         + " (next to the answer's simulation) are read")
        for rel, line in prt_timeouts:                # v2.6.3: answerable, with the --allow-timeout hint
            tk = f"check_all:prt-istatus10:{rel}"
            a = _answered(answers, tk)
            if a:
                lines.append(f"  note: {rel}: particles still moving at the end of the tracking time (istatus 10), "
                             f"answered in {TRACE_FILE}: {_cut(a, 120)}")
            else:
                fails.append(f"{line} -> particles still moving when tracking stops (istatus 10). If the request sets "
                             f"the tracking time, this is expected: answer in {TRACE_FILE}: \"{tk}\": \"<the request "
                             f"tracks to ...>\", and/or pass the intent to check_all: python skills_v2/tools/check_all.py "
                             f"{rel} --pass \"prt:--allow-timeout\". Otherwise set EXTEND_TRACKING (PRP) or a later "
                             "stop time so the particles reach their sinks")
                todo.append((tk, "<the request sets the tracking time: ...>", True))
        files = {"estimate": locate_statement(ws, sdirs, "estimate.json"),
                 "placement": locate_statement(ws, sdirs, "placement.json"), "provenance": prov,
                 "estimator": est_job}
        srcs = [s for s, r in zip(chosen, res) if s in source and r["ran"]]
        ab = ablated()
        rq = ({"line": "request: not checked", "fails": [], "warns": [], "keys": []} if "request" in ab
              else request_check(ws, req, max_sims, clock, answers, sorted(source)))
        lines.append(f"  {rq['line']}")
        fails += rq["fails"]
        req_warns = rq["warns"]
        todo += rq["keys"]
        notes = silent_check(ws, srcs)
        st = statement_check(ws, keys, req, clock, answers, statements, files, source)
        st_order = st.get("estimate_order") or {}
        est_report = st.get("estimator") or {}
        warns += st["warns"]
        _CNC_CARRIES[0] = cnc_carries(req)
        pp = ({"lines": ["physics / placement: not checked"], "notes": [], "items": [], "tested": 0, "cached": 0}
              if "physics" in ab else pp_check(ws, srcs, clock, answers, physics_fails, progress))
        lines += [f"  {l}" for l in pp["lines"] + st["lines"]]
        lines += [f"    note: {n}" for n in (pp["notes"] + st["notes"])[:6]]
        try:
            ch = chain_check(ws, source)
        except Exception as e:  # noqa: BLE001   (a broken check never blocks)
            ch = {"items": [], "line": f"species chains: not checked ({type(e).__name__}: {_cut(str(e), 100)})"}
        ch_items = []
        for it in ch["items"]:
            a_ = _answered(answers, it["keys"][0][0]) if it["keys"] else ""
            if a_:
                pp["notes"].append(_cut(f"{it['keys'][0][0]}: answered in {TRACE_FILE}: {a_}", 160))
            else:
                ch_items.append(it)
        if ch["line"]:
            lines.append(f"  {ch['line']}")
        items = sorted(pp["items"] + st["items"] + ch_items, key=lambda x: x["order"])
        cv = converge_check(ws, srcs, converge_budget_s, clock, answers, progress,
                            req.read_text(errors="replace") if req.is_file() else None)
        lines += [f"  {l}" for l in cv["lines"]]
        lines += [f"    note: {n}" for n in cv["notes"][:6]]
        fails += cv["fails"]
        todo += cv["keys"]
        if notes:
            lines.append("  silent options (information on options in effect, never blocking):")
            lines += [f"    {n}" for n in notes]
    for f in fails:
        lines.append(f"[FAIL] {f}")
    # checks 7-11: FAILs first, then flagged items, then missing statements; each answerable one with its key
    for it in items[:MAX_NEW_LINES]:
        lines.append(f"[FAIL] {it['text']}")
        todo += [(k, ph, True) for k, ph in it["keys"]]
    if len(items) > MAX_NEW_LINES:
        lines.append(f"  ... {len(items) - MAX_NEW_LINES} more blocking items of the physics, placement, provenance and "
                     "estimate checks (fix the ones above and run the finish check again; or run physics.py, "
                     "placement.py, provenance.py, estimate_check.py, placement_statement.py on WS)")
    fails += [it["text"] for it in items]
    for w in req_warns[:5]:
        lines.append(f"[WARN] {w}")
    if len(req_warns) > 5:
        lines.append(f"  ... {len(req_warns) - 5} more NOT FOUND quantities (python skills_v2/tools/trace_request.py WS)")
    for w in warns[:6]:
        lines.append(f"[WARN] {w[:300]}")
    if len(warns) > 6:
        lines.append(f"  ... {len(warns) - 6} more WARN lines (run check_all / audit_defaults to see them)")
    ok = not fails
    nwarn = len(warns) + len(req_warns)
    blocking = [k for k in todo if k[2]]
    lines.append(f"finish_gate: {'PASS' if ok else 'FAIL'} ({len(fails)} FAIL, {nwarn} WARN; {clock.used():.0f} s)" +
                 ("" if ok else " -> fix each FAIL and rerun the model and its checks"
                  + ("; a FAIL with a key below that is right as it is needs its one-line answer in "
                     f"{TRACE_FILE}" if blocking else "")
                  + "; if another FAIL is a false alarm, say why in the answer"))
    if report is not None:
        report.update(sources=sorted(_rel(s, ws) for s in source), provenance_file=str(prov.get("file") or ""),
                      request=str(req) if req.is_file() else "", estimate_order=st_order, estimator=est_report)
        report.update(ok=ok, seconds=round(clock.used(), 2), physics_fails=physics_fails, statements=statements,
                      fails=fails[:len(fails) - len(items)], items=items, warns=len(warns) + len(req_warns),
                      keys=[[k, b] for k, _, b in todo] + [[k, True] for it in items[MAX_NEW_LINES:]
                                                           for k, _ in it["keys"]])
    if todo:
        lines.append(f"{TRACE_FILE}: to keep a flagged item as it is, give its key and a one-line reason in "
                     f"{ws / TRACE_FILE} (one JSON object; keep the lines already there):")
        for k, ph, blocks in todo:
            lines.append(f"  {json.dumps(k, ensure_ascii=False)}: {json.dumps(ph, ensure_ascii=False)}"
                         + ("   <- blocks until fixed or answered" if blocks else "   (WARN only)"))
    return ok, "\n".join(lines)


REPORT_FILE = ".finish_gate_report.txt"


def write_report(ws: Path, text: str) -> Path | None:
    """The full gate text in WS/.finish_gate_report.txt (hook mode: the message itself is short, v2.7)."""
    try:
        (ws / REPORT_FILE).write_text(text + "\n")
        return ws / REPORT_FILE
    except OSError:
        return None


def short_text(text: str, report: Path | None) -> str:
    """The hook's message (v2.7): only the blocking items with their trace.json keys and the summary line; the INFO
    lines, notes, silent-option notes, non-blocking WARN lines and passing checks are in the report file it names."""
    keep, in_keys = [], False
    for l in text.splitlines():
        if l.startswith("finish_gate ") and not keep:
            keep.append(l)
        elif l.startswith("[FAIL]") or l.startswith("  ... ") and "more blocking items" in l:
            keep.append(l)
        elif l.startswith("finish_gate: "):
            keep.append(l)
        elif l.startswith(f"{TRACE_FILE}: to keep a flagged item"):
            in_keys = True
            keep.append(l)
        elif in_keys and l.startswith("  ") and l.rstrip().endswith("<- blocks until fixed or answered"):
            keep.append(l)
    if report is not None:
        keep.append(f"(full report, with the passing checks, notes and non-blocking WARN lines: {report})")
    return "\n".join(keep)


def read_hook_input(timeout: float = HOOK_STDIN_S) -> tuple[str | None, str]:
    """(the Stop hook's input on stdin, or None; why there is none). Claude Code writes its JSON and closes stdin at
    once; a terminal, a closed stdin or one that gives no data within `timeout` seconds means a manual call (the
    hook's command copied into a shell would otherwise wait for input until the session's time limit)."""
    f = sys.stdin
    try:
        if f is None or f.isatty():
            return None, "stdin is a terminal"
        fd = f.fileno()
    except (OSError, ValueError, AttributeError):
        return None, "there is no stdin"
    import select
    chunks, deadline = [], time.time() + timeout
    while True:
        left = deadline - time.time()
        if left <= 0:
            break
        try:
            ready, _, _ = select.select([fd], [], [], left)
        except (OSError, ValueError):
            break
        if not ready:
            break
        b = os.read(fd, 1 << 16)
        if not b:                                           # end of input
            break
        chunks.append(b)
        deadline = time.time() + timeout                    # more may follow; a writer that stalls is not waited for
    data = b"".join(chunks).decode(errors="replace")
    if data.strip():
        return data, ""
    return None, (f"stdin gave no data within {timeout:g} s" if not chunks and time.time() >= deadline - 1e-3
                  else "stdin is empty")


def keys_from(a, ws: Path) -> list[str]:
    keys = list(a.keys or [])
    env = os.environ.get("FINISH_GATE_KEYS", "")
    keys += [k for k in re.split(r"[\s,]+", env) if k]
    kf = find_up(ws, KEYS_FILE)                            # WS, or the task folder above a model folder
    if kf is not None:
        keys += [k.strip() for k in kf.read_text().splitlines() if k.strip()]
    return list(dict.fromkeys(keys))


def main(argv=None) -> int:
    args = sys.argv[1:] if argv is None else list(argv)
    if args[:1] == ["--pp-worker"] and len(args) == 2:          # internal: checks 7-8 in their own process
        return _pp_worker(args[1])
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ws", type=Path, nargs="?")
    ap.add_argument("--ws", dest="ws_opt", type=Path, help="WS (hook mode: overrides the hook's cwd)")
    ap.add_argument("--keys", nargs="*", default=[])
    ap.add_argument("--max-sims", type=int, default=4)
    ap.add_argument("--jobs", type=int, default=4, help="check_all --jobs")
    ap.add_argument("--timeout", type=float, default=600.0, help="seconds per check_all / audit run")
    ap.add_argument("--transcript", type=Path)
    ap.add_argument("--no-checks", action="store_true", help="answer.json and session checks only")
    ap.add_argument("--session-fails", choices=["block", "warn", "off"], default="warn",
                    help="FAILs the session's own checks still print when rerun: warn (default: listed, never block; "
                         "the gate's check_all takes only the session's --allow-* intent flags), block (they block, "
                         "and the gate's check_all takes the session's full --pass options), off (transcript not read)")
    ap.add_argument("--request", type=Path, help=f"the request text (default WS/{REQUEST_FILE}; none: not checked)")
    ap.add_argument("--converge-budget-s", type=float, default=300.0,
                    help="seconds for the convergence test of the answer sources (default 300; 0 = off)")
    ap.add_argument("--gate-budget-s", type=float, default=None,
                    help="seconds for the whole gate (default: 840 with --hook, under the hook timeout of 900; 540 "
                         "otherwise, under the 600 s a Bash tool call may last)")
    ap.add_argument("--physics-fails", choices=["block", "warn"], default="block",
                    help="FAILs of physics.py and placement.py: block (default: fixed only) or warn (they block until "
                         "fixed or answered in WS/trace.json, as a WARN)")
    ap.add_argument("--statements", choices=["require", "optional"], default="require",
                    help="the solver's statements WS/estimate.json, WS/placement.json and the answers' provenance: "
                         "require (default: a missing one blocks until written or answered in WS/trace.json) or "
                         "optional (only those present are checked: a solver not asked to write them)")
    ap.add_argument("--json", type=Path, help="also write the verdict, every blocking item and the trace.json keys "
                    "to this file (JSON)")
    ap.add_argument("--estimator", choices=["on", "off", "cache"], default=None,
                    help="the independent estimator (check 11): on (default, or $FINISH_GATE_ESTIMATOR), off, cache "
                         "(cached answers only, never a call)")
    ap.add_argument("--estimator-model", default=None,
                    help="its model (default $FINISH_GATE_ESTIMATOR_MODEL or claude-sonnet-5-5)")
    ap.add_argument("--hook", action="store_true", help="Claude Code Stop hook mode (stdin JSON, exit 2 blocks)")
    ap.add_argument("--max-blocks", type=int, default=2)
    a = ap.parse_args(args)
    ab = ablated()                       # the ablation study's settings win over the options (hook and manual calls)
    if "estimator" in ab:
        a.estimator = "off"
    if "statements" in ab:
        a.statements = "optional"
    if "convergence" in ab:
        a.converge_budget_s = 0.0
    extra = {"request": a.request.resolve() if a.request else None, "converge_budget_s": a.converge_budget_s,
             "gate_budget_s": a.gate_budget_s if a.gate_budget_s is not None else 840.0 if a.hook else 540.0,
             "physics_fails": a.physics_fails, "statements": a.statements, "report": {} if a.json else None,
             "estimator": a.estimator, "estimator_model": a.estimator_model}

    def dump():
        if a.json:
            try:
                a.json.write_text(json.dumps(extra["report"], indent=1, default=str))
            except OSError:
                pass

    if a.hook:
        data, why = read_hook_input()
        try:
            hin = json.loads(data) if data else None
        except json.JSONDecodeError:
            hin, why = None, "stdin is not the Stop hook's JSON"
        if not isinstance(hin, dict) or not hin.get("session_id"):     # run by hand with --hook: never waits for
            print(f"finish_gate: --hook given but {why or 'the input has no session_id'}: running as a manual check "
                  "(no block counted); drop --hook when you run the finish check yourself", flush=True)
            if a.gate_budget_s is None:                                 # a Bash tool call lasts at most 600 s
                extra["gate_budget_s"] = 540.0
            ws = (a.ws_opt or a.ws or Path((hin or {}).get("cwd") or ".")).resolve()
            ok, text = gate(ws, keys_from(a, ws), a.max_sims, a.jobs, a.timeout, a.transcript, not a.no_checks,
                            a.session_fails, progress=lambda m: print(m, flush=True), **extra)
            dump()
            write_report(ws, text)
            print(text)
            return 0 if ok else 1
        ws = (a.ws_opt or a.ws or Path(hin.get("cwd") or ".")).resolve()
        tr = a.transcript or (Path(hin["transcript_path"]) if hin.get("transcript_path") else None)
        ok, text = gate(ws, keys_from(a, ws), a.max_sims, a.jobs, a.timeout, tr, not a.no_checks, a.session_fails,
                        **extra)
        dump()
        rpt = write_report(ws, text)
        if ok:
            print(short_text(text, rpt), file=sys.stderr)
            return 0
        state_f = ws / ".finish_gate_state.json"
        try:
            state = json.loads(state_f.read_text()) if state_f.exists() else {}
        except (json.JSONDecodeError, OSError):
            state = {}
        sid = str(hin.get("session_id", "?"))
        n = int(state.get(sid, 0))
        if n >= a.max_blocks:
            print(short_text(text, rpt) + f"\n(finish_gate: already blocked {n} times in this session; letting it "
                  "stop)", file=sys.stderr)
            return 0
        state[sid] = n + 1
        try:
            state_f.write_text(json.dumps(state))
        except OSError:
            pass
        print(short_text(text, rpt) + f"\nDo not stop yet (finish_gate block {n + 1} of {a.max_blocks}): fix the FAIL "
              "items above, rerun, update answer.json (an item with a key that is right as it is: answer its key in "
              f"{TRACE_FILE} instead), then finish.", file=sys.stderr)
        return 2

    ws = (a.ws_opt or a.ws)
    if ws is None:
        ap.error("WS is required (or --hook)")
    ws = ws.resolve()
    ok, text = gate(ws, keys_from(a, ws), a.max_sims, a.jobs, a.timeout, a.transcript, not a.no_checks,
                    a.session_fails, progress=lambda m: print(m, flush=True), **extra)
    dump()
    write_report(ws, text)
    print(text)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
