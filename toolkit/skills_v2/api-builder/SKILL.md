---
name: api-builder
description: Drive MODFLOW 6 from Python through its shared library (libmf6, BMI/XMI) with modflowapi — change stresses during a run from the model state (a well that shuts off or throttles when a monitoring head drops below a limit, managed-aquifer-recharge or reservoir rules), couple an external model every time step (soil-water bucket setting recharge and irrigation), read heads and package rates in memory, custom convergence / iteration control, modflowapi callbacks. Load it on top of the model skill (gwf-builder, ...) whenever stresses depend on the simulated state inside the run.
---

# API builder

Template `reference/api_template.py` (libmf6 6.8.1, modflowapi 1.0.1, xmipy 1.5.0, flopy 3.11.0): modes
plain, cutoff, throttle, bucket, highlevel; each passes `scripts/check_api.py` and check_all;
`scripts/selftest.py` runs them plus 7 negative controls and `tools_api.py --test` (15 pitfall cases).
Library: `.bin/_mf6_6_8_1/libmf6.so` (`--lib`; found next to `--exe`). Helpers: `tools_api.py`. Build the
model with its own skill first; its pitfalls still apply. Evidence and test setup: `details.md`.

**Units:** m and d. The API has no units (P11): convert the coupled model (mm, mm/d) before setting.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "same model, just run it from Python", "read heads in memory" | mode `plain`: loop prepare_time_step / solve / finalize; `GWF/X` | = plain mf6 run bit for bit; X is reduced nodes (P4) |
| "shut the well off when the head at the monitoring well drops below Z" | mode `cutoff`: solve with the demand, if h < Z set q = 0 and re-solve IN the step | deciding from the last step lets h drop 0.26 m below Z (P9) |
| "throttle / reduce pumping to keep the head at Z", MAR / reservoir release rules | mode `throttle`: secant on q inside the step, accept only converged heads | custom convergence (P9) |
| "couple a crop / soil-water / reservoir model every time step" | mode `bucket`: external fluxes from its state at the step start, set after prepare_time_step | log what the budget must show (P3, P11) |
| "use modflowapi callbacks / Simulation, Model, Package objects" | mode `highlevel`: `run_simulation(lib, ws, callback)` | 0-based kper, read SLN_1/ICNVG (P10, P15) |
| "change K during the run" (clogging, excavation) | `ta.set_k(api, "GWF", k11, k22, k33)` after prepare_time_step | K11 alone is ignored (P16); other arrays untested: twin-check |
| many independent runs, calibration | not the API: iterate-builder (one mf6 process per run) | P13 |
| limit, control point, rule timing, coupled-model units not given | **ask** | rule inside vs between steps changes the answer (P9) |
| a stress switched on or off between periods | write the change for the period it starts (an empty block switches a list package off) | list input persists into later periods (gwf P21) |

## 2. Pitfalls (tested on MF6 6.8.1 / modflowapi 1.0.1 / xmipy 1.5.0; evidence in details.md)

- **P1 Silent. WEL's rate is Q (RCH: RECHARGE); BOUND is listed but not read.** BOUND = −3000: well still −800, h 8.8787 vs 5.7950 m with Q; no message (details.md P1).
- **P2 Silent. get_value returns a copy, get_value_ptr a live view.** Writing the copy: q stays −800 instead of −3000; set_value or the pointer works (details.md P2).
- **P3 Silent. Set stresses after prepare_time_step, before the step converges.** Before: a period's first step re-reads the input (−1500 not −3000; RCH 0 vs 2254 m³/d); after convergence: heads lag, budget 115.79 % (details.md P3).
- **P4 Silent. NODELIST is 1-based; X is indexed by 0-based REDUCED node.** x[NODELIST] = neighbour 8.7442 vs 8.1185 m; 11 inactive cells: x[row·ncol+col] 9.6112 vs 9.1636 m (details.md P4).
- **P5 Silent. API-set values are not in the input files: write them back.** No write-back: replay off by 0.937 m; flopy's 8-decimal TS: 1.99e-6 m; exact stepwise TS: 0.0 (details.md P5).
- **P6 Silent. Call finalize() (in a finally).** Without it mfsim.lst has no Normal termination; xmipy's __del__ may finalize at exit, a crash / os._exit / raw ctypes never (details.md P6).
- **P7 Silent. The dt argument is ignored and the clock is at the END of the step.** prepare_time_step(5.0) made a 1-d step, t = 1.0 right after; DELT = 3 via pointer: h 8.7311 vs 8.7475, clock +1 d (details.md P7).
- **P8 Silent. An unconverged step does not stop an API run.** One solve per step: 31/40 steps "FAILED TO MEET", still Normal termination; loop to SLN_1/MXITER and check the flag (details.md P8).
- **P9 Silent. Evaluate rules on converged heads inside the step; keep iterating while q changes.** Previous-step decision: h 7.7399 m < 8 m in 10 of 30 pumping steps; judge budget vs the largest flow (25 % printed at 0.23 m³/d) (details.md P9).
- **P10 Silent. modflowapi callbacks: kper/kstp 0-based, no convergence flag, data None at initialize.** sim.kper 1 while TDIS/KPER 2; read SLN_1/ICNVG; callbacks = low-level loop, max \|dh\| 0.0 (details.md P10).
- **P11 Silent. The API has no units (get_var_units not implemented).** Bucket mm/d set as recharge: RCH 454 987 vs 454.987 m³/d (×1000); log the budget from the coupled model's physics (details.md P11).
- **P16 Silent. Writing K11 during a run changes nothing; flag NODEKCHANGE + KCHANGEPER/KCHANGESTP (as TVK).** K11 10 → 20: h 9.2006 m = unchanged; with the flags 9.6003 m = file run with K 20 (details.md P16).
- **P12 Loud. initialize() needs the simulation folder; an input error ends Python.** No mfsim.nam: exit code 2, no exception, mfsim.lst in the cwd; use working_directory=ws, `open_api` checks first (details.md P12).
- **P13 Loud. One open simulation per libmf6 file.** Second initialize while one is open: segmentation fault (−11); sequential after finalize: 9.840128 m = fresh; a copied .so per simulation works (details.md P13).
- **P14 Loud. Addresses are "MODEL/PACKAGE/VAR" in upper case with the name-file pname.** "gwf/wel-1/q" → "unknown variable"; flopy default chd_0 → CHD_0; no GWF/HEAD (use GWF/X) (details.md P14).
- **P15 Loud. modflowapi 1.0.1 + MF6 6.8.1: `sim.totim` raises AttributeError.** Use sim.mf6.get_current_time() (end of the step, P7) (details.md P15).

## 3. Workflow

1. **Restate** in one block: the model (from its skill), what the API changes and when (rule inside the step
   or at its start, P9), the control point / coupled model and its units (P11), the limit and its tolerance,
   which output proves the rule worked.
2. **Build** the model with its skill, with explicit `pname`s (P14), OC saving HEAD and BUDGET ALL and
   printing BUDGET ALL; run it once with mf6 and `check_all.py` (plain mode = this run).
3. **Copy the template** with the mode that fits; keep `ta.open_api` (P12), `ta.live`/`ta.address` (P1, P2,
   P14), `ta.x_index` (P4), stresses set after prepare_time_step (P3), `ta.solve_step` with the rule (P8, P9),
   `log.final` + `finalize` in finally (P6), `write_back` (P5) and the PITFALL comments.
4. **Check:** `python skills_v2/tools/check_all.py WS` (it finds `api_log.json` and runs
   `skills_v2/api-builder/scripts/check_api.py WS`: finalize, convergence, X = head file, API-set rates in
   the budget, |IN − OUT|, plain-mf6 replay, rule / bucket / callback consistency). Options through
   `--pass "api:--replay-tol 1e-6 --max-disc 0.01 --htol 1e-5 --exe MF6"`.
5. **Read** with `skills_v2/tools/mf6_read.py`: `series_at(hds, grb, x, y)` (control head per step),
   `value_at`, `budget_term(cbc, "WEL", t, package="WEL-1")` / `"RCH"` (applied rates), `budget_term(lst,
   ...)`; in memory during the run: `GWF/X`, `GWF/<PKG>/SIMVALS`.
6. **Report:** the rule result (steps reduced / off, pumped volume vs demand, lowest control head while
   pumping vs the limit), the coupled balance (bucket + aquifer residual), the replay and manual-equivalent
   differences, check results; say that the input files were rewritten with the applied rates (P5).

## 4. Hand-offs

- The model: gwf-builder (wells, recharge, CHD), maw-builder (well-bore head limits: MAW `head_limit` /
  `shut_off` may do the rule without the API), sfr-/lak-builder for stream or lake rules.
- Time-varying inputs known in advance (no feedback): timeseries-builder (TS, ATS) — no API needed.
- Transport coupling inside a step (decay chains, reactions): reactive-builder `chain_api`.
- Many runs (optimisation, calibration): iterate-builder; MF6 parallel (MPI) and PHREEQC coupling: not
  tested here, say so.
