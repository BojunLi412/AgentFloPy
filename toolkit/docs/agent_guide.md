# FloPy agent guide (full reference)

This is the full text that used to be `AGENTS.md`. `AGENTS.md` is now a short entry point (routing table,
workflow, tools); everything here still applies and is read on demand. The shared tools added with the short
entry point are listed in "Lean tools" at the end.

## Mission

Turn natural-language groundwater modeling requests into MODFLOW 6 models built with
FloPy, run them, check them, and explain the result.

Every skill below was tested on MF6 6.8.1 with flopy 3.11: each pitfall it lists
was reproduced by a run, and its template passes its own check script.

**Model skills.** Choose one; GWT, GWE and PRT also need the GWF skill for the flow part.

| Skill | Use when the user wants |
|---|---|
| `gwf-builder` | heads, gradients, fluxes, wells, recharge, rivers/drains/GHB, drawdown |
| `gwt-builder` | solute concentration, plumes, tracers, breakthrough, decay/sorption |
| `gwe-builder` | temperature, heat transport, thermal plumes, heat storage |
| `prt-builder` | pathlines, travel times, capture zones, particle end points |

**Package skills.** Load them in addition to the model skills whenever the request involves them.

| Skill | Use when the request involves |
|---|---|
| `maw-builder` | a real well bore: head or drawdown inside the well, multi-layer screens, skin, well losses, head-limited or flowing wells, solute in pumped water (MWT) |
| `sfr-builder` | streams with routed flow: streamflow, gaining/losing reaches, stream depletion by pumping, diversions, stream solute (SFT) |
| `lak-builder` | lakes: stage, lake water balance (precipitation, evaporation, runoff, withdrawal), lake-aquifer exchange, lake solute (LKT) |
| `uzf-builder` | the unsaturated zone: delayed recharge through a thick vadose zone, ET from the unsaturated zone and water table, rejected infiltration, seepage, UZT |
| `disv-builder` | unstructured (DISV) grids: local refinement around wells or rivers (Gridgen, Triangle, Voronoi, nested grids), intersecting wells/rivers/polygons with cells (GridIntersect), XT3D, GWT/PRT on DISV |
| `buy-builder` | variable density or viscosity (BUY, VSC): seawater intrusion, saltwater wedges, freshwater lenses, brine sinking and free convection, temperature-dependent density, viscosity effects; also when density can be ignored |
| `csub-builder` | land subsidence and aquifer-system compaction (CSUB): coarse-grained and interbed storage, delay beds (Terzaghi), preconsolidation, compression indices |
| `hfb-builder` | flow barriers (HFB): faults, slurry walls, sheet piles, cutoff walls, partially penetrating walls |
| `disu-builder` | fully unstructured (DISU) grids and ghost-node correction (GNC): refinement that differs by layer, pinched-out layers, nested grids |
| `mvr-builder` | moving water between packages (MVR, MVT, MVE): well water to a stream or irrigation, lake outlets to streams, rejected infiltration to streams, drain discharge routing |
| `gwe-adv-builder` | heat in streams, lakes, wells and the vadose zone (SFE, LKE, MWE, UZE): stream or lake temperature, temperature of pumped water, heat through infiltration |
| `ist-builder` | dual-domain / immobile-zone transport (IST): tailing, back-diffusion, rate-limited sorption; and mass-loading sources (SRC) |
| `exchange-builder` | several models in one simulation: split domains, LGR parent/child grids, GWF-GWF / GWT-GWT / GWE-GWE exchanges, Mf6Splitter |
| `timeseries-builder` | inputs that change in time: pumping schedules, hydrographs, seasonal recharge (TS, TAS), time-varying inflow concentration (SPC/SPCA), adaptive time stepping (ATS) |
| `props-builder` | properties that change in time (TVK, TVS), array/grid stress input (RCHA, EVTA, CHDG, WELG, RIVG, GHBG, DRNG), observations (OBS) |
| `reactive-builder` | sorption isotherms (Kd, Freundlich, Langmuir), first- and zero-order decay in water and solids, half-lives, decay chains |
| `iterate-builder` | many model runs: minimum/maximum pumping under a constraint, calibration (fitting K to observed heads), sensitivity analysis |
| `recipes-builder` | verified multi-package combinations to start from: stream depletion with MAW + solute, lake-stream networks, vadose zone to stream, plume capture with PRT, ATES doublets, coastal pumping, subsidence from pumping |
| `api-builder` | stresses that depend on the simulated state during a run (a well that shuts off or throttles at a monitoring head, managed-recharge or reservoir rules), coupling an external model each time step, in-memory heads: the MF6 API (libmf6 / modflowapi) |
| `chf-builder` | EXPERIMENTAL, needs the develop MF6: 1D channel networks with the CHF model (diffusive wave, DISV1D, Manning, flood routing, ZDG/CDB outlets, CHF-GWF exchange with the aquifer) |
| `olf-builder` | EXPERIMENTAL, needs the develop MF6: 2D overland flow with the OLF model (rain on a hillslope or plane, ponding in depressions, DIS2D/DISV2D, OLF-GWF infiltration and exfiltration) |

If a request needs MF6 packages that no skill covers yet, build them carefully,
state that no tested skill exists, and check the budgets closely. Do not refuse the
request.

The CHF (channel flow) and OLF (overland flow) models refuse to run in the MF6 6.8.1
release binary ("still under development"). `chf-builder` and `olf-builder` run them with
the develop (nightly) MF6 at `$MF6_DEVELOP` (default `/opt/agentflopy/envs/mf6-develop/mf6`,
installed by `scripts/get_mf6_develop.sh`) and say in the answer that results come from a
develop build. Use them only when the request needs channel or overland routing itself; if
the develop build is missing, use `sfr-builder` for channels and `uzf-builder` (rejected
infiltration, seepage) plus `mvr-builder` for overland flow, and say so.

Everything in this repository is written in English.

## Workflow

**WS** is the working directory the request names (where `answer.json` goes), not the
folder of a model: build and run the models in subfolders of WS if you like, but write
`answer.json`, `placement.json` and `trace.json` in WS and run the
finish check on WS (`finish_gate.py WS`), which is also what the Stop hook checks.

1. **Route.** List the MF6 models and packages the request needs (the tables above
   say which skill covers what). GWT, GWE and PRT always need a GWF flow field first.
   Do not switch families unless the physics requires it.
2. **Clarify only when needed.** Ask before building if the answer would change the
   model: the source mode (fixed boundary value vs inflow carrying a value vs initial
   plume), missing boundary conditions, or confined vs unconfined. Otherwise state
   the assumption and continue.
3. **Load the skills** with one call: `python skills_v2/tools/skill.py --ws WS GWF GWT
   MAW SSM ...` (the models, packages and topics of step 1). It prints, per skill, its
   folder, its "how to build" table (SKILL.md section 1) and every known pitfall in one
   line, each tagged `[checked: <check>]` (a FAIL / WARN of check_all, its audit or the
   finish check catches it), `[opt-in: <check> --option]` (only when you run that
   check with that option, or on the toolkit's run log) or `[advice only]` (no check
   catches it: watch it yourself); the tags live in `skills_v2/tools/pitfall_checks.json`.
   The call is recorded in `WS/.skills_loaded.json`. For GWT, GWE and PRT, include GWF
   in the call for the flow part. When a pitfall applies to your model, or a check
   fails, read that pitfall's section in the skill's `details.md` for the tested
   evidence and the fix. (`pitfalls.py` is the older, pitfall-only form of the call.)
4. **Restate the model** in a short block: grid, boundaries, properties, source mode,
   duration, requested output. Convert **every** input to meters and days first
   (m/s × 86400, W × 86400 J/d, mm/yr ÷ 365000 m/d, hours ÷ 24 d).
5. **Write the FloPy script yourself.** Copy the most relevant template from
   `skills_v2/<skill>/reference/` into the run folder and edit it. Keep the
   `PITFALL` comments that still apply. When several skills are involved, start from
   the template closest to the whole problem and add the other packages following
   their skills. For a combination of several packages, first check whether
   `recipes-builder` has a verified recipe for it and start from that.
6. **Run and check.** Run the script, then `python skills_v2/tools/check_all.py WS`.
   It finds every model and package in the workspace and runs every applicable check.
   Then run the analytical comparisons it lists that fit your setup (e.g.
   `--pass "gwf:--thiem Q T R1 R2"`). A FAIL must be fixed or reported, never dropped.
   Only FAIL decides the verdict: WARN is worth a look, INFO is a fact or a convention
   note, and SKIP names the output or option that would let that check run.
7. **Read the result with the helpers** in `skills_v2/tools/mf6_read.py` instead of
   parsing binary files yourself: `value_at`, `series_at`, `time_to_reach`,
   `drawdown_at` (heads, concentrations, temperatures at any x, y; y from the south
   edge) and `particles_ending_in` / `icell` (PRT end points). Package results are
   **not** in the head file: read the well-bore head, streamflow, lake stage or UZF
   recharge exactly as that package's skill says (its obs or budget output, with its
   sign convention). Write `answer.json` from these values in the same script.
   `skills_v2/tools/answer.py` does both in one call per answer, and its values carry
   their provenance, which the finish check needs (step 8); a value read with
   `mf6_read.py` or flopy needs `answer.note_provenance` FIRST: `write_answer` refuses
   (and writes nothing) a value that no answer.py reading gives and no note_provenance
   entry describes. When WS has no `placement.json`, `write_answer` writes a template
   listing the features the request names: fill in its locations and packages.
8. **Finish check.** `python skills_v2/tools/finish_gate.py WS --keys K1 K2 ...` must
   pass before you answer (it is also the Stop hook of a session). It takes minutes (give
   the Bash call a timeout of 600000 ms); a repeated call on an unchanged model reuses its
   convergence, physics and placement results. Run it without `--hook` (that flag is the
   Stop hook's: by hand it only prints a line saying to drop it). The answer sources are
   the simulations your `answer_provenance.json` says the answers were read from (other
   runs are side runs: their FAILs are WARN lines); without provenance, the latest runs.
   The statement files and `trace.json` are also accepted next to the answer's simulation
   (the gate says where it found them; if copies differ, the one next to the simulation
   counts), and a call on a model folder reads `.request.md` and `.finish_gate_keys` from
   WS above it, but WS remains their place. Besides answer.json, termination,
   `check_all` and the default auditor on the answer-source simulations, it checks:
   - **the request's numbers** (`trace_request.py`, reading the request from
     `WS/.request.md`): a number that reached the model unconverted (UNCONVERTED),
     mis-converted (CONVERSION) or with the wrong sign (SIGN) is a FAIL; a number found
     nowhere (NOT FOUND) is a WARN;
   - **convergence** (`converge.py`): the run again with halved time steps and a 100 x
     tighter solver closure, and with the Newton formulation when a convertible cell
     dried or a MAW well sits in a partly saturated cell. A large change is a FAIL; a
     smaller one is a WARN that blocks until fixed or answered. When the request
     prescribes the time steps and the model uses exactly them, the time-step change is
     an INFO line (a change beyond the FAIL threshold: a WARN to answer);
   - **silent options** (`silent_notes.py`): up to five INFO notes on options in effect
     that changed results without any message in the official examples. Information
     only, never blocking;
   - **physics** (`physics.py`): package budgets per stress period, applied against
     specified rates (information only for a run driven through the MF6 API, whose
     rates are set at run time), drawdown direction, heads / concentrations / temperatures within
     their boundary and source values, plume direction, physical ranges of K, SS, SY,
     porosity, dispersivity, thermal properties, recharge, Manning's n, well radius;
   - **placement from the results** (`placement.py`): every boundary through which
     water enters a transport model carries the stated concentration / temperature
     (also one that becomes an inflow only under pumping: one flow rerun without the
     wells), stream connections run downhill, lake connections, features in cells where
     they cannot act, a value given to the wrong species model;
   - **your statements**: the provenance of each answer (`provenance.py`: re-read from
     the MF6 output, compared with the place, layer, time and unit the request states)
     and `WS/placement.json` (`placement_statement.py`), below;
   - **an independent estimate**: the gate asks a separate model, which sees only the
     request text and the answer key names (no files, no tools), for a rough hand
     estimate per key; an answer outside a factor of 3 of it is a WARN under
     `estimate:<key>` that shows the estimate and its method (check the model and the
     unit; answer the key if the model is right). No estimate available: INFO only;
   - **species chains**: transport models among the answer sources that read the same
     non-zero aux column of one package (`chain:aux:<package>:<aux>`: every species would
     get the same source concentration) or sequential transport passes built on flow
     models with different packages (`chain:gwf:<sim>|<sim>`); answer them only if the
     species really share the source value or the request names different flow scenarios.

   A FAIL must be fixed. A convergence WARN, a request number flagged UNCONVERTED,
   CONVERSION or SIGN, and every WARN of the physics, placement, provenance and estimate
   checks must be fixed or answered with one line in `WS/trace.json`,
   `{"<key the check prints>": "<reason>"}` (until then the gate blocks); a NOT FOUND
   number needs a look and may be answered the same way. For a number: how it enters
   the model or why it is not needed; for a time-step WARN of a
   task that prescribes its time steps (the gate shows it as INFO when the model uses
   exactly those steps), keep the steps and write "the request
   prescribes these time steps" (never deviate from a prescription to silence it); for
   the formulation WARN, the formulation you chose (Newton or standard) and its
   physical reason, never "use Newton" alone. The gate prints each key to copy; the
   keys of the new checks are `physics:<check>:<simulation folder>`,
   `placement-auto:<check>:<simulation folder>`, `provenance:<aspect>:<answer key>`,
   `placement:<aspect>:<feature name>` (`placement:unreadable:<feature name>` for an entry
   in no readable form; a feature the tool cannot check, e.g. a UZF or NPF zone or an
   observation point, is an INFO "not checked" that needs no answer), `estimate:<answer key>`,
   `check_all:prt-istatus10:<folder>` (particles still moving when tracking stops: answer it
   when the request sets the tracking time, or rerun `check_all.py <folder> --pass
   "prt:--allow-timeout"`), and for a missing
   statement `statement:placement` (also for unfilled template entries),
   `provenance:missing:<key>`. As the Stop hook the gate's message lists only the
   blocking items with their keys; the full report (passing checks, notes, non-blocking
   WARN lines) is in `WS/.finish_gate_report.txt`.

   **The statements the finish check needs** (written by you; none uses a reference):

   - *Provenance of every answer.* Read each answer with `skills_v2/tools/answer.py`
     and write answer.json with `write_answer`: every value then remembers the output
     file, cell (1-based layer), simulated time and unit conversion it came from, in
     `WS/answer_provenance.json`. A value read with other code (flopy, `mf6_read`, an
     OBS csv) needs a hand entry, e.g.

         from answer import note_provenance
         note_provenance(ws, "ground_temp_C",
                         [dict(file="gwe.ucn", variable="TEMPERATURE", cell=[15, 23, 23], time=180.0),
                          dict(file="gwe.ucn", variable="TEMPERATURE", cell=[16, 23, 23], time=180.0)],
                         combine="mean", unit="C")

     (format: the answer.py docstring, "Provenance"; `computed="<how>"` for a value the
     arithmetic cannot express, e.g. a peak refined by a parabola). A record with named
     fields needs `part`, the field you read: specific discharge
     `dict(file="gwf.cbc", variable="DATA-SPDIS", cell=[1, 13, 13], part="qx")` (`"qy"`,
     `"qz"`; `"sat"` for DATA-SAT). A reading the check cannot redo or interpret (file
     gone, a field or record it does not read) is a WARN `provenance:reread:<key>`, not a
     FAIL.
   - *`WS/placement.json`*: one entry per feature the request places (a well, a
     boundary side, a river or drain line, a source, a barrier, a zone, an observation
     point): the request's words, the stated location, the package (and cells) you used
     and the stated values. The gate turns each location into cells and compares them
     and the values with the package files, and checks which transport model gets a
     stated concentration.

         {"features": [
           {"name": "west inflow", "request": "the west edge is held at 25.0 m and brings 3.0 mg/L nitrate",
            "location": {"side": "west", "layers": [1, 2]}, "package": "CHD-1",
            "values": {"head": 25.0, "concentration": {"nitrate": 3.0}}},
           {"name": "W-1", "request": "well W-1 (350 US gpm) at (1110, 610) m",
            "location": {"point": [1110.0, 610.0], "layer": 1}, "package": "WEL-1",
            "values": {"q": "-350 gpm"}},
           {"name": "drain", "request": "a drain 0.25 m below the land surface along the canal",
            "location": {"line": [[0, 500], [1500, 520]]}, "package": "DRN",
            "values": {"elev": {"below_top": 0.25}}}]}

     Location forms (model coordinates: x from the west, y from the south edge; layers
     1-based): `{"point": [x, y], "layer" | "layers" | "z" | "zrange"}`, `{"side":
     "west" | "east" | "north" | "south"}`, `{"line": [[x, y], ...]}`, `{"polygon":
     [[x, y], ...]}`, `{"cells": [[l, r, c], ...]}`. Values: numbers in model units or
     strings with a unit; the column names and the rest of the format are in the
     `placement_statement.py` docstring. If the request places no feature, answer
     `"statement:placement": "the request places no features"` in trace.json instead.
9. **Answer.** Give the requested quantities with units, a plot when useful, the check
   results, the assumptions, and the numerical limitations (grid Péclet or Courant
   number, domain edges, dry cells).

## Environment

- Python with flopy: `/opt/agentflopy/envs/flopy/bin/python` (Python 3.12, flopy 3.11.0; exact
  versions in `requirements.lock`). Use only this env. Do not pip install anything.
- MF6 executable: `./.bin/mf6` in this repository (version 6.8.1); the shared library for
  the API is `./.bin/_mf6_6_8_1/libmf6.so` (modflowapi 1.0.1 is installed in the env).
- MF6 develop build (CHF / OLF only): `$MF6_DEVELOP`, default
  `/opt/agentflopy/envs/mf6-develop/mf6` (6.9.0.dev0+67116fb). Never use it for other models.
- After changing flopy or MF6, rerun `skills_v2/tools/regress_templates.py --exe ./.bin/mf6`.
- Put run workspaces outside the repository or under `runs/`, which is not for
  committed files. Set `PYTHONDONTWRITEBYTECODE=1`.

## Legacy code: do not use for new models

`src/agent/` (the regex parser `spec_generator.py`, `planner.py`, the `build_*.py`
builders and `run_spec.py`) and the old `skills/` folder are kept for reference only.
The builders have known bugs:

- GWE thermal conductivity is passed in W instead of J/d (86400 times too small).
- GHB is dropped for GWT, GWE and PRT.
- `stop_at_weak_sink` is never passed to PRT.
- Unconfined requests run as confined.
- Time units are guessed from words like "second".

Write the model from the `skills_v2` templates instead.

## Response structure

1. Skills used and assumptions (the restated model block)
2. Results: the requested numbers with units, and figures
3. Checks: termination, budget discrepancy, analytical comparison
4. Interpretation and limitations

## Lean tools (skills_v2/tools)

| Tool | What it does |
|---|---|
| `skill.py --ws WS GWT MAW SSM` | the skill loader (workflow step 3): the skills covering those models / packages / topics with their folder, their "how to build" table and every known pitfall, one line each, tagged with the check that catches it (`[checked: ...]`, `[opt-in: ...]`, `[advice only]`; `--full`: with the tested numbers; `--list`: the names); records the call in `WS/.skills_loaded.json` |
| `pitfalls.py GWT MAW SSM` | the older pitfall-only form of `skill.py` (same output as before; `--tags` adds the tags) |
| `units.py "650 gpm" m3/d` | unit conversion with an explanation: US/imperial gallons, in/yr, cm/s, S <-> Ss and T <-> K with `--thickness`, F/C, W/m/K -> J/d/m/C, kJ, MWh, NO3-N <-> NO3, a compound into an ion it contains (`"20 t/yr NaCl" "g/d Cl"`), ppm; `convert()` in Python |
| `build.py` | callable building blocks for standard models: `new_sim`, `add_gwf`, `dis`/`disv`, `npf`, `sto`, `ic`, `oc`, `chd`, `wel`, `rch`, `riv`, `ghb`, `drn`, `maw`, `add_gwt`, `add_gwe`, `add_prt` (grid copied, exchange, IMS order and SSM wired), `cell_at`, `edge`, `cells_where`, `graded_axis`, `run`; `python build.py` prints the index |
| `answer.py` | one call per answer on a workspace: `head_at`, `conc_at`, `temp_at` (the cell read and its centre z are printed; `z=..., interp="linear"` interpolates between layer centres), `field`, `drawdown`, `well_head`, `time_to` (counted from the end of a leading steady period unless `t_origin=0.0`), `pumped` (flow-weighted C/T of WEL or MAW extraction), `time_to_pumped`, `budget` (+ = into the model; adds and prints `<term>-TO-MVR`, `include_mvr=False` to leave it out), `capture`, `travel_times`, `write_answer` (validated answer.json) |
| `search.py` | `find_limit` / `find_root`: bracket + regula falsi over a function that runs a model, with a time budget (a run is not started when the slower of the mean and the last run would pass it); the best value so far is written to answer.json after every run |
| `time_reminder.py` | a PostToolUse hook for the harness: once a session has run 75 min without `WS/answer.json`, it tells the model to write its current best answer now (once) |
| `finish_gate.py WS --keys K1 K2` | the finish check (workflow step 8): answer.json, termination, check_all + auditor, the request's numbers, convergence and formulation, silent-option notes, physics, placement from the results, your statements (answer provenance, `WS/placement.json`) and an independent estimate per key; FAIL blocks, WARN blocks until answered in `WS/trace.json`; keeps within 540 s (840 s as the Stop hook) |
| `physics.py WS` | balances per stress period, head / concentration / temperature bounds, drawdown and plume direction, physical ranges after unit conversion |
| `placement.py WS` | placement from the results: what inflowing water carries (also under pumping only), stream directions, lake connections, features in the wrong cells or species |
| `provenance.py WS` | re-reads each answer from the MF6 output with its provenance; compares layer, point, time and unit with the request |
| `placement_statement.py WS` / `estimator.py WS` | check `WS/placement.json` against the grid and the package files / the independent estimate per key (request text and key names only) |
| `trace_request.py WS` | the request's numbers traced into the model files and scripts (UNCONVERTED, CONVERSION, SIGN, NOT FOUND) |
| `converge.py WS` | reruns with halved time steps, tighter closure, triggered Newton (`--extend`: a longer last period for steady-state answers); `--cell K,I,J` judges the answer's cell |
| `silent_notes.py WS` | result-changing options in effect that MF6 never questions (from a sweep of the official examples) |

Tests: `python skills_v2/tools/test_agent_tools.py --exe .bin/mf6 --keep DIR` (build.py against every
gwf/gwt/gwe/prt template mode, answer.py against independent reads, check_all on build.py workspaces).

