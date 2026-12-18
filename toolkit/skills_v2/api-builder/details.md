# API builder: details

Evidence for every pitfall in SKILL.md §2 (same numbers), plus longer notes. All tested on MF6 6.8.1
(`.bin/_mf6_6_8_1/libmf6.so`) / modflowapi 1.0.1 / xmipy 1.5.0 / flopy 3.11.0 / Python 3.12.

**Test setup behind the numbers unless stated:** one confined layer, 31 × 31 cells of 50 m, K 10 m/d,
b 20 m (T 200 m²/d), Ss 1e-5 1/m, CHD 10 m on the west and east columns, initial head 10 m, a well in
row 15 col 15 (0-based) with q = −800, −1500, −1500, −500 m³/d in 4 stress periods of 10 d × 10 steps of
1 d; control (monitoring) cell row 15 col 18, 150 m east of the well; IMS SIMPLE, outer_dvclose 1e-8.
`tools_api.py --test` reproduces every number that is not a template mode (each case in a child process,
because MF6 can end or crash the process); `scripts/selftest.py` runs the template modes and the negative
controls.

**Template results** (`reference/api_template.py`, every mode passes `scripts/check_api.py` and check_all):

| mode | what | result |
|---|---|---|
| plain | API loop, nothing changed | replay vs the plain mf6 run: max \|dh\| = 0.0 (bit-identical), h_ctrl min 7.601917 m |
| cutoff | well off for a step when h_ctrl would fall below 8 m (decided inside the step) | 20 of 40 steps off (all of periods 2-3), pumped 13 000 m³, h_ctrl ≥ 8.721 m while on; manual stress-period twin 3.3e-9 m |
| throttle | rate reduced so h_ctrl = 8 m (secant inside the step) | 20 steps reduced (to −1254 … −1314 m³/d), pumped 38 087.011 m³, h_ctrl min 8.000000 m; manual twin 1.6e-8 m, replay 2.2e-9 m |
| bucket | soil bucket on 121 field cells (302 500 m²) sets RCH and irrigation WEL every step | P 210, ET 222.4407, I 72, R 62.1001 mm, S 90 → 87.4591 mm; RCH 18 785.291 m³; bucket balance 1.4e-14 mm per step; bucket + aquifer residual 8.0e-8 m³ (1.6e-12 of the gross); replay 0.0 |
| highlevel | throttle through modflowapi callbacks | identical to the low-level loop: max \|dh\| 0.0, max \|dq\| 0.0 |

The replay differences of the rule runs (2e-9 to 2e-8 m) are solver closure: the API run reaches the
step's heads through more outer iterations (the rule re-solves) than the plain run of the written-back
files. They are below 100 × dvclose, the default `--replay-tol` 1e-6 m.

## The low-level loop (one solution; xmipy / modflowapi ModflowApi)

```
api = ModflowApi(lib, working_directory=ws); api.initialize()             # P12: ws holds mfsim.nam
x = api.get_value_ptr("GWF/X"); q = api.get_value_ptr("GWF/WEL-1/Q")    # P1, P2, P14
while api.get_current_time() < api.get_end_time():
    api.prepare_time_step(api.get_time_step())   # reads the period input; clock -> END of the step (P7)
    q[0] = ...                                   # set stresses HERE (or after prepare_solve) (P3)
    api.prepare_solve(1)
    for k in range(mxiter):                      # you own the outer loop (P8)
        if api.solve(1) and rule_ok(): break     # rule on CONVERGED heads, else change q and go on (P9)
    api.finalize_solve(1); api.finalize_time_step()
api.finalize()                                   # P6
```
`api.update()` does one whole step (prepare_time_step … finalize_time_step) when nothing is changed.
Several solutions (GWF + GWT): loop `prepare_solve(i)` … `finalize_solve(i)` for i = 1 … `get_subcomponent_count()`
in mfsim.nam order (reactive-builder `chain_api` does this with raw ctypes).

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 WEL's rate is Q (RCH: RECHARGE); BOUND exists but MF6 6.8.1 does not read it

MF6 6.8.1 list packages read through the input data model: WEL has `GWF/WEL-1/Q` (and the same memory as
`__INPUT__/GWF/WEL-1/Q`), RCH `GWF/RCH-1/RECHARGE`, CHD `GWF/CHD-1/HEAD`. The old `BOUND` array (1 × nbound)
is still listed by `get_input_var_names()` and writable, but nothing uses it. Tested (`--test bound_vs_q`):
BOUND set to −3000 after prepare_time_step → the well still pumped −800 (budget), h_ctrl(t = 1 d) 8.8787 m;
Q set to −3000 → −3000, h_ctrl 5.7950 m. No error, no message. Check: SIMVALS or the budget file shows the
rate MF6 used; check_api compares every API-set rate with the budget ("API-set stresses reach the budget").
The model solution is `GWF/X` (there is no `GWF/HEAD`); `GWF/WEL-1/SIMVALS` is the simulated rate.

### P2 get_value returns a copy; get_value_ptr a live view

`get_value(addr)` copies MF6 memory: writing into the copy changes nothing (q applied −800, not −3000).
`get_value_ptr(addr)` is a numpy view of MF6 memory: writes reach the solver (−3000), and reads always
show the current value (X after every solve). `set_value(addr, array)` copies in (−3000; dtype must match:
float64 / int32). Keep the pointers from one `initialize()`; they die with `finalize()`.

### P3 Set stresses after prepare_time_step and before the step converges

Same model, q = −3000 written to Q at three points of every step (`--test timing`):

| set | q used at t = 1, 10, 11, 20 d | h_ctrl t = 1, 11 d | budget |
|---|---|---|---|
| not set | −800, −800, −1500, −1500 | 8.8787, 7.7399 | 0.00 % |
| before prepare_time_step | **−800**, −3000, **−1500**, −3000 | 8.8787, 7.3063 | 0.00 % |
| after prepare_time_step (or after prepare_solve) | −3000 ×4 | 5.7950, 5.2038 | 0.00 % |
| after the step converged (before finalize_solve) | −3000 ×4 (budget) | **8.8787**, 7.3063 (heads use the old q) | **115.79 %** |

Before prepare_time_step: the first step of a period that has an input block re-reads the file and
overwrites the API value (bucket `early`: RCH 0 instead of 2254.31 m³/d at t = 11 d; check_api FAIL "API-set
stresses reach the budget"). After convergence: the heads lag one step while the budget uses the new value
(bucket `late`: ±200 % per step, replay max |dh| 12.65 m at the well; FAIL "budget IN - OUT"). Before the
first prepare_time_step nothing is read yet: `GWF/WEL-1/Q` is 0.0 after `initialize()`.

### P4 NODELIST is 1-based; X is indexed by 0-based REDUCED node

`GWF/WEL-1/NODELIST` = 481 for the well at (0, 15, 15) (user node 480, 0-based). `x[481]` is the east
neighbour: 8.7442 vs the well cell 8.1185 m at 40 d. With IDOMAIN = 0 in 11 cells (column 5, rows 0-4 and
25-30) X has 950 values, not 961, and `x[row*ncol + col]` is another cell: 9.6112 vs 9.1636 m (`--test
nodes`). Use `tools_api.x_index` (DIS `NODEREDUCED`; MF6 keeps a size-1 dummy when no cell is inactive) and
`nodelist0`. modflowapi's high-level `model.X` and `stress_period_data` convert to (layer, row, col) for you.

### P5 API-set values are not in the input files: write them back

After an API run the input files still hold the original stresses; only the budget files (cbc, lst
budget tables) show the applied rates, so a budget check cannot see the problem. Throttle
without write-back (`no_writeback`): the plain mf6 run of WS differs by max |dh| 0.937 m (check_api FAIL "input
files reproduce the API run"). The template writes every API-set stress as ONE stepwise time series per
package (value i from step start t0_i; `tools_api.write_back_ts`): replay 0.0 (bucket), 2.2e-9 m (throttle).
Stepwise TS values are used unchanged over each step (tested: 40 rates −1000 − 50n, replay 0.0). flopy writes
TS values with 8 DECIMALS (0.002149125 → 0.00214912): replay 1.99e-6 m (`ts8`, FAIL at 1e-6); the helper
rewrites the TS file with 17 significant digits. Also keep `api_log.json`: the rule, its limit and the
per-step values, which a TS cannot explain. (reactive-builder P13 found the same for SRC.)

### P6 finalize() must be called

Without `finalize()` mfsim.lst has no "Normal termination" (the head and budget files were complete here:
40 of 40 records, every budget printed). xmipy's `ModflowApi.__del__` finalizes when the object is garbage
collected, so a normal interpreter exit usually still finishes the run, but a crash, `os._exit`, or raw
ctypes (reactive-builder's `_Lib`) never does (`no_finalize`: FAIL "finalize called"). Dropping the last
reference to the ModflowApi object also finalizes the simulation at once. Call `finalize()` in a `finally`,
save `X` from memory before it (`ApiLog.final`).

### P7 Time: the dt argument is ignored, the clock is at the END of the step, DELT is not a control

`get_time_step()` is 0.0 before the first step; `prepare_time_step(5.0)` still made a 1-d step:
`get_current_time()` 1.0 and `get_time_step()` 1.0 right after it, i.e. the clock is already at the END of
the step being solved (the step is [t − dt, t]: the bucket takes its rain for day int(t − dt)).
`TDIS/KPER`, `TDIS/KSTP` are 1-based. Writing `TDIS/DELT` = 3 after prepare_time_step: heads used 3 d of
storage change (h_ctrl 8.7311 vs 8.7475 m) while the clock advanced 1 d (end time still 40) — no message.
Change step lengths in TDIS / ATS input. ATS works through the API: the plain loop reproduced the mf6 run
with ATS (dt0 0.1, ×2, 28 steps) exactly (max |dh| 0.0); `get_time_step()` after prepare_time_step gives the
ATS step (0.1, 0.2, 0.4, 0.8 …). get_time_units / get_var_units raise NotImplementedError (P11).

### P8 An unconverged step does not stop an API run

The API does not apply IMS `outer_maximum`: you own the solve loop. With ONE `solve()` per step 31 of 40 steps
logged "FAILED TO MEET SOLVER CONVERGENCE CRITERIA" in gwf.lst, yet `finalize()` succeeded and mfsim.lst ends
with "Normal termination" (`--test unconverged`; this linear model was off by only 1.1e-10 m because one outer iteration solves a
linear system to the inner tolerance; nonlinear models are not protected that way). Loop up to `SLN_1/MXITER`, raise (or log) on non-convergence; check_api checks the log flags
and counts the lst messages.

### P9 Custom convergence: evaluate a rule on converged heads, keep iterating while it changes a stress

`solve()` returns True when MF6's own closure is met. A rule that changes q must then keep the step going
(`solve_step(..., on_converged)` returns False; modflowapi: `sim.allow_convergence = False`) until MF6 converges
with the final q; changing q after the last solve gives P3's lag and a 115.79 % budget error. Throttle: 3
converged evaluations per throttled step (demand, q = 0, secant) in 6 outer iterations (2 when the demand
is fine), h_ctrl = 8.000000 m ± 1e-5,
budget |IN − OUT| 1.8e-6 m³/d. The rule must also be evaluated INSIDE the step: deciding from the previous
step's head (`lag`) let h_ctrl fall to 7.7399 m (0.26 m below the limit) in 10 of 30 pumping steps (FAIL
"whenever the well pumps").
Judge the budget against the run's largest flow, not the printed PERCENT DISCREPANCY: in the cutoff run (well
off, near steady state) a step with TOTAL IN 0.2253 m³/d and IN − OUT −6.2e-8 m³/d prints 25.44 %; the plain
mf6 run of the same files prints up to 198.6 %. check_api: |IN − OUT| ≤ 0.01 % of the largest TOTAL IN.

### P10 modflowapi callbacks: 0-based kper, no convergence flag, data only after the first step

In `run_simulation` callbacks `sim.kper` / `sim.kstp` are 0-based (`sim.kper` 1 while `TDIS/KPER` 2): index
per-period inputs with `sim.kper`, report kper + 1. At `Callbacks.initialize` `stress_period_data.values` is
None (nothing read yet). `timestep_start` runs after prepare_time_step and prepare_solve, so a rate set there
is used in that step (−3000 applied at t = 11 d, h_ctrl 5.6374). `iteration_end` is not told whether `solve`
converged: read `SLN_1/ICNVG` (1 exactly when solve returned True). `run_simulation` loops at most IMS
`outer_maximum` iterations: raise it (template 100) when the rule re-solves. `model.X` is a copy in
(layer, row, col) shape; `stress_period_data.values` a recarray with 0-based cellids. With these, the
callback throttle equalled the low-level loop exactly (max |dh| 0.0, max |dq| 0.0).

### P11 The API has no units: convert before you set

`get_var_units` and `get_time_units` raise NotImplementedError; `TDIS/ITMUNI` = 4 (days) is only the TDIS
label. A coupled model in other units must be converted: bucket percolation in mm/d set as recharge
(`mm`): RCH budget 454 987 vs 454.987 m³/d at t = 22 d (×1000), bucket + aquifer residual 1.9e7 m³ (FAIL "API-
set stresses reach the budget"). Log the expected budget from the coupled model's own physics (mm → m³ by
1e-3 × area), not from the value you set.

### P16 Writing K11 during a run changes nothing: flag the change as TVK does

MF6 computes the saturated conductances (`GWF/NPF/CONDSAT`) at initialize. Writing `GWF/NPF/K11` = 20 (from
10) after initialize or after the first prepare_time_step: h_ctrl 8.8787 / 9.2006 m at 1 / 40 d, identical
to the unchanged run; no message (`--test k_change`). Also flagging the nodes in `GWF/NPF/NODEKCHANGE` (= 1)
and setting `KCHANGEPER` / `KCHANGESTP` to the current `TDIS/KPER` / `KSTP` (after prepare_time_step; this is
what TVK does) gave 9.4036 / 9.6003 m, exactly the mf6 run with K = 20 in the input file. Set K11, K22 and
K33 together (`tools_api.set_k`). Other arrays (STO ss/sy, IC, DIS) were not tested: verify any such change
with a replay or a file twin before trusting it.

## Loud pitfalls (MF6 or Python stops)

### P12 The working directory must be the simulation folder; an input error ends the Python process

`ModflowApi(lib)` without `working_directory` in a folder without mfsim.nam: `initialize()` wrote mfsim.lst
there ("TIMING block variable TDIS6 is unset in simulation control input.") and ENDED the Python process with
exit code 2 — no exception, no `except` runs (`--test wrong_cwd`). The same holds for every input error found
during initialize. Pass `working_directory=ws` (xmipy changes into it for each call and back) and check
`ws/mfsim.nam` first (`tools_api.open_api`); run API scripts as their own process.

### P13 One simulation open per library file; finalize before the next

A second `initialize()` on the same libmf6.so while the first simulation is open crashed with a
segmentation fault (exit code −11 / 139). One after the other is fine: finalize, then initialize another
simulation in the same process: h_ctrl(end) 9.840128 m, the same as a fresh process. Two at once work from
two COPIES of the library file (each dlopen'ed separately): 9.200639 and 9.840128 m. Parallel runs: one
process per simulation, never two open simulations on one library file.

### P14 Address strings: MODEL/PACKAGE/VARIABLE in upper case, the package name as in the name file

`get_value_ptr("gwf/wel-1/q")` → XMIError "BMI Error, unknown variable: q at gwf/wel-1"; "GWF/WEL-1/Q" works.
flopy's default package names become upper case: chd_0 → `GWF/CHD_0/...`, so `GWF/WEL_0/Q` fails when the
pname is WEL-1; `GWF/HEAD` and `GWF/WEL-1/RATE` do not exist. `get_var_address(var, model, pkg)` upper-cases
for you; `tools_api.address` also lists the package's variables when one is missing. Set `pname=` in flopy.
686 variables exist in the test model (`get_input_var_names()`).

### P15 modflowapi 1.0.1 with MF6 6.8.1: `sim.totim` raises AttributeError

`ApiSimulation.totim` → "'ApiTdisPackage' object has no attribute 'totim'" (the TDIS wrapper of modflowapi
1.0.1 has delt, kper, kstp, nper, nstp, perlen, pertim, tsmult only). Use `sim.mf6.get_current_time()` (the
END of the step, P7). An exception in a callback leaves the run unfinished (P6).

## Notes

- **Choosing low-level vs modflowapi callbacks.** Same numbers (P10). Callbacks are shorter for list-package
  stresses and arrays in (layer, row, col); the low-level loop shows the order of calls, works for any
  variable (`get_input_var_names()`) and for several solutions explicitly.
- **Reading in memory.** `GWF/X` (heads, reduced nodes), `GWF/<PKG>/SIMVALS` (simulated package rates, after
  the solve), `GWF/FLOWJA` (face flows), `TDIS/...`. The final X equalled the last head-file record exactly
  (check_api).
- **check_all.** An API run cannot be recognised from the input files; check_all detects `api_log.json` (written
  by `tools_api.ApiLog`) and runs `scripts/check_api.py`. Keep the log, `api_final_x.npy` and the written-back
  input files in WS. The replay needs the mf6 executable (`--exe`, default `<repo>/.bin/mf6`).
- **Reservoir / MAR rules and other couplings** follow the bucket pattern: compute the external model's
  fluxes from its state at the step start (explicit) and the step's [t − dt, t], set them after
  prepare_time_step, solve, update the external state, log the fluxes and the budget they must give.
  A two-way coupling that needs the new head inside the step uses the throttle pattern (re-solve until the
  exchange is consistent).
