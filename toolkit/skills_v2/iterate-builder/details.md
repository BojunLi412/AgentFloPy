# Iterate builder: details

Evidence for every pitfall in SKILL.md §2. Tested on MF6 6.8.1 / flopy 3.11.0 / scipy 1.18.1,
Python 3.12, on a shared 4-core node. Times are wall-clock on that node and only indicative.

**Units:** m and DAYS. Q in m³/d (WEL q < 0 pumps; the template's parameter Q is the pumped
magnitude), K in m/d, recharge in m/d, C in g/m³ (= mg/L), SRC mass rate in g/d.

## Test models (reference/iterate_template.py)

| Mode | Model | Search | Verified result |
|---|---|---|---|
| drawdown | unconfined (icelltype 1, Newton), 101 × 101 cells of 10 m, K 10 m/d, base 0, h0 20 m; CHD on every cell with centre r ≥ 480 m (circular island); WEL at the centre | max Q with drawdown ≤ 1 m at a point 123 m E, 47 m N of the well (r = 131.67 m, not a cell centre), bisection on [0, 2000], xtol 2 m³/d | Qmax 943.36 (s 0.99965, s one step beyond 1.00177), 12 runs; Dupuit-Thiem πK(h0² − h²)/ln(R/r) = 947.24 (0.41 %); dx 20 m: 941.41 |
| drawdown --variant confined | same, icelltype 0, T = 300 m²/d | same | 1449.22 (12 runs); superposition (1 run) 1450.82; Thiem 2πTs/ln(R/r) = 1457.30 (0.49 %) |
| plume | GWF + GWT, 41 × 81 cells of 10 m, confined K 20, CHD 20 → 18 m (W → E), θ 0.3, α_L 10, α_T 1 m, TVD; SRC 100 g/d 80 m north of the well axis, 350 m upgradient; 20 000 d, 100 steps | max Q with C at the well < 0.4 mg/L: scan 12 values, bisection on the first bracket, xtol 0.5 | Qmax 66.41 (C 0.39941, beyond 0.40176), 17 runs (v2.7, DSP XT3D on; 58.98 with the former xt3d_off) |
| stream | 30 × 30 cells of 50 m, K 10, b 20 m; SFR (30 reaches, w 5 m, n 0.035, bed 1 m/d / 1 m, `time_conversion` 86400) in column 2, 500 m³/d inflow; CHD 11 m on the east column; well 300 m east of the stream | max Q with flow out of reach 30 ≥ 400 m³/d, bisection [0, 2000], xtol 2 | Qmax 677.73 (gauge 400.245, beyond 398.774), gauge without pumping 911.0, steady depletion fraction 0.754 |
| calib1 | 20 × 40 cells of 25 m, b 10 m, CHD 10 m on the west column, recharge 5e-4 m/d, WEL −150 m³/d at (712.5, 237.5); truth K 8; 6 heads + N(0, 0.02 m) noise (seed 1) | least squares on log10 K from K = 1 | K 7.871, 95 % CI [7.534, 8.224] ∋ 8; s = 0.788, RMS 0.0144 m |
| calib2 | same, K1 (x < 500 m) = 5, K2 = 20 | from (1, 1) | K1 4.93 [4.77, 5.10], K2 17.28 [10.67, 27.96] ∋ (5, 20); cond 20.75; s 0.855 |
| sensitivity | calib2 truth, parameters K1, K2, RCH, σ 0.02 m | central differences, rel. steps 0.01 and 0.001 | css K1 33.91, K2 2.04, RCH 163.74 (the same at both steps to 1e-4) |

Every mode writes `WS/iterate_log.json` and leaves the final model (the run at the answer) in WS;
`scripts/check_iterate.py WS` passes on all of them (drawdown also passes check_all: 5 PASS; plume:
13 PASS over check_gwf + check_gwt).

## Silent pitfalls (the loop finishes and the answer is wrong)

### P1 A failed run leaves output files that look valid

Two cases, both tested on the drawdown model:
- **Convergence failure writes FRESH, unconverged heads.** With IMS `outer_maximum` 2 every run
  stopped with "Simulation convergence failure ... Premature termination", but `gwf.hds` was
  rewritten (mtime newer than the start): s(Q = 2000) = 1.852 vs 2.184 m converged (−15 %),
  s(900) = 0.926 vs 0.9526 m. A loop that reads the file anyway (`--variant nocheck`) answered
  Qmax = 974.61 vs 943.36 m³/d (+3.3 %), with 11 of 12 runs abnormal (only Q = 0 converged). A timestamp check alone
  does not catch this; only the termination status does.
- **An input error leaves the PREVIOUS run's files.** calib model, K1 = −1 after a run with
  (5, 20): MF6 stops before writing, `flopy run_simulation` returned False, `gwf.hds` kept its
  mtime and the heads read were exactly the previous run's (10.437, 10.7399, 10.7393 m).

Detect/fix: `tools_iterate.run_mf6` / `Runner.run` require "Normal termination of simulation" in a
mfsim.lst written by this run AND every listed output file newer than a marker file written in
the workspace just before the run (file-system clock: on NFS the server clock can differ from the
node clock). A failed run raises `RunFailed` and is logged; check_iterate check 1 FAILs on it.
The template also deletes WS before starting. mf6_read's caches key on (path, mtime in ns): 20
back-to-back runs on NFS and on local xfs gave 0 stale `budget_term` reads (no pitfall there).

### P2 Finite-difference step vs solver closure

- scipy's default step (`diff_step=None`: √eps ≈ 1.5e-8 relative) at `outer_dvclose` 1e-8:
  dh/dlnK1 at observation 1 = −0.437 vs −0.469 m with steps 1e-2 … 1e-6 (−6.7 %). The Jacobian
  is used for the confidence intervals, so they are wrong by as much.
- OBS output with `digits 10` (heads ~10.5 m written as 10.46814875): at step 1.5e-8 the K2
  column was 0 and the K1 column −0.667 (csv rounding); at 1e-6 only 1-2 digits were right. The
  OBS default (no `digits`) wrote full precision in 6.8.1; the binary head file is double precision.
- Loose closure biases both value and derivative (unconfined drawdown model, Q = 900):
  `outer_dvclose` 0.1: s = 0.9327 vs 0.9526 m (−2.1 %), ds/dQ = 1.008e-3 vs 1.0841e-3 (−7.0 %) at
  every step 1e-2 … 1e-7. The derivative of an unconverged solution is smooth (the iteration path
  is deterministic) but biased, so agreement between two steps does NOT prove accuracy. Jumps
  appear when a step changes the iteration count: dvclose 1e-3, step 1e-2 gave 1.07525e-3 vs
  1.08411e-3 at smaller steps.
- Confined linear model (calib2): least_squares converged to the same K (4.93, 17.28) with the
  default step and with 1e-2, at dvclose 1e-8 and 1e-4 (8-12 evaluations): the effect shows in
  the Jacobian/CI, not always in the estimate.

Rule: relative step 1e-2 (central differences for sensitivities and CIs; `fit(..., rel_step=0.01)`
passes `diff_step=0.01`), `outer_dvclose` ≤ 1e-6 (template 1e-8), and every step must change some
output by ≥ 100 × dvclose (check_iterate check 14). `--variant loose` (dvclose 1e-2, steps 1e-5
and 1e-6): smallest change 7.4e-8 m vs dvclose 1e-2 → FAIL. Use `step_scan` to see the plateau.

### P3 Several parameter values fit equally well (local minima, non-unique answers)

Plume model, fit Q to an observed C at the well of 0.45 mg/L (σ 0.01) with `multistart` from
Q0 = 40, 120 and 400 m³/d: Q = 69.31 (from 40 and 120) and Q = 216.61 (from 400), both with
SSR ≈ 1e-16. C(Q) rises while the capture zone reaches the plume and then falls as dilution
C = Ṁ/Q (P4), so both branches match. A single start returns one of them without warning.
Fix: `tools_iterate.multistart` from starts spread over the plausible range (log-spaced for K),
report every end point with SSR, and use prior information or more observations to choose.

### P4 Bisection on a non-monotone response

Plume model, C at the well vs Q (scan): 0 (Q 0), 0.183 (25), 0.346 (50), 0.474 (75), 0.546 (100),
0.553 (150), 0.478 (200), 0.333 (300), 0.250 (400), 0.167 (600), 0.125 (800), 0.0833 (1200).
Above full capture C = Ṁ/Q exactly (100/400 = 0.25). `--variant naive` bisects on [0, 1200]
assuming C(1200) violates the limit: it walks to Qmax = 1199.71 with C 0.0834 "feasible" although
every Q in about 67-250 m³/d violates 0.4 mg/L; the correct first crossing is 66.41 (v2.7, XT3D on; scan, then
bisect on [50, 75]). `bisect_limit` raises `BracketError` when the ends are not one feasible and
one infeasible; check_iterate FAILs "constraint active" (0.083 vs 0.4) and "one step beyond
violates"; on a correct but non-monotone search it WARNs and the answer must be stated as the
first crossing (a second feasible branch exists above Q ≈ 250 by dilution).

### P5 Precision demanded beyond the model's accuracy

Drawdown mode, the same bisection with xtol 0.01 m³/d on four grids:
dx 20 m: 941.64, 10 m: 943.68, 5 m: 945.24, 2.5 m: 946.11 (Dupuit-Thiem 947.24) — 20 runs each,
1.1 / 2.1 / 7.5 / 80 s. The grid changes the answer by 2.0 m³/d between 20 and 10 m, so ±0.01 is
meaningless; the template states ±2 m³/d (xtol 2, 12 runs) and logs a grid check (dx 10 vs 20:
943.36 vs 941.41). check_iterate WARNs when xtol is finer than that change (with xtol 1: "report
±2, not ±1"). Bisection costs log2(range/xtol) runs: [0, 2000] to 0.01 = 18 halvings.

### P6 Parallel runs in one shared workspace collide

Confined drawdown model, 16 values of Q (100 … 1600) each run as "write gwf.wel, run mf6, read
gwf.hds" in ONE folder: 1 thread 0/16 wrong; 4 threads 11/16 wrong values and 4 abnormal
terminations (another thread rewrote the WEL file or the head file between write and read; e.g.
Q = 100, 200, 300 all returned s = 0.2757 m). One copy of the workspace per worker
(`Runner.clone(ws)` + `run_parallel`): 0/16 wrong. On the shared node 4 workers took 0.4 s for 16
runs. flopy objects are not thread-safe either: one Runner (one sim object) per worker.

### P7 Constraint at the point, not at the cell centre

The protected point (r = 131.67 m) lies inside cell (row 45, col 62) whose centre (625, 555) is 4.2 m away.
Reading the drawdown at the cell centre (`--variant cellcentre`) gave Qmax = 933.59 vs 943.36
(−1.0 %); at that Q the drawdown at the point is 0.9890 m, so the constraint is not active where
it was set. Use `mf6_read.value_at(hds, grb, x, y)` (bilinear between centres; y from the south
edge). check_iterate check 8 recomputes the constrained quantity from the final model at the
logged point and FAILs (0.98904 vs logged 0.99897).

### P8 flopy set_data changes memory only; rewrite the changed package

`npf.k.set_data(...)` without `npf.write()`: heads at observation 2 for K = 2, 8 and 32 were all
10.46475 m (MF6 read the old file each time). `--variant nowrite` of the drawdown bisection:
s(0) = s(2000) = 0.00103 m (the Q = 1 placeholder in the file) → BracketError; check_iterate
check 4 FAILs ("2 parameter sets -> 1 distinct output"). `Runner.run` writes the packages that
`apply` returns. Cost per change (drawdown model): 10 201 cells — package write 0.009 s,
write_simulation 0.034 s, rebuild + write 0.12 s, MF6 0.10 s; 160 801 cells (dx 2.5 m, 45 000 CHD
cells) — package write 0.009 s, write_simulation 0.23 s, rebuild + write 0.95 s,
`MFSimulation.load` 0.20 s, MF6 1.64 s. Rebuilding the whole simulation each iteration adds up to
58 % here; the plume model (MF6 0.85 s) showed no difference. Never rebuild in the loop; build
once, change arrays, write those packages. Transient arrays take `{kper: array}`
(`rch.recharge.set_data({0: arr})`; a bare array raised "unhashable type: 'numpy.ndarray'").

### P9 Non-identifiable parameters still fit perfectly

calib2 with all six observations in zone 1 (`--variant nonid`; CHD in zone 1, recharge and the
well fixed): heads in zone 1 do not depend on K2 at all. least_squares moved K2 from 1 to
2.5e7 m/d, K1 = 4.978, RMS 0.0133 m (better than the identifiable fit, 0.0140), "success".
Condition number of the weighted log-parameter Jacobian 2.4e5 vs 20.75 with observations in both
zones; CI of K2 [0, inf]; |correlation| 0.975. Detect: `fit()` returns `cond`, `identifiable`
(cond ≤ 1e3, no zero column, finite CI); check_iterate check 11 FAILs. Report K2 as "not
estimated by these data", never the number. Composite scaled sensitivities show the same before
fitting: css K2 = 2.04 vs K1 33.91 and RCH 163.74 with the identifiable layout.

### P10 Report the feasible end of the bracket, not the midpoint

Drawdown bisection (xtol 2): last bracket [943.36, 945.31]; its midpoint 944.34 m³/d gives
s = 1.00071 m (a run of the xtol 1 search), above the 1 m limit. `bisect_limit` returns `x` = the feasible end and `x_beyond`
= the infeasible end; report "Qmax = 943 m³/d (the next 2 m³/d exceed the limit)".

### P11 Superposition (one run) only for linear models

Confined (icelltype 0, no head-dependent boundaries): s is proportional to Q, so one run with
Q = 1 gives Qmax = S_LIM/s(1) = 1450.82 vs bisection 1449.22 (12 runs, xtol 2). Unconfined: s(1) =
0.00103337 m → S_LIM/s(1) = 967.7 vs 943.36 m³/d (+2.6 %, unsafe). Head-dependent RIV/DRN/SFR/
EVT, dry cells, Newton, MAW rate reduction or transport also make the response nonlinear.

### P13 Budget the time before you loop

bench3 HPK02 agent (`review/run_failures.md`): one blocking Bash call ran four full bisections (base grid,
coarse, fine time steps, and a 324k-cell grid at about 10.7 min per run; 52 runs planned) and the session
was killed at 120 min. The base-grid bisection had finished at minute 19 with 57.24 / 26.17 L/s, inside
the tolerance, but no answer.json had been written. On the same model a secant search on h_well − 10 m
from 40 and 60 L/s reached 57.26 / 26.18 L/s in 5 runs (5.7 min) instead of 13 runs (15.7 min); the
older toolkit run that checked grid and time step with ONE run per variant at the candidate rate was
correct in 30 min. Rules: time one run and multiply by the number of runs before starting; halving dx in
plan view costs 4–10× per run; for a smooth monotone constraint use secant / `scipy.optimize.brentq` on
g − limit (4–6 runs) instead of bisection (11–18); set xtol to about 1/10 of the requested tolerance,
not an absolute number (P5); check grid and time-step convergence with one run per variant at the found
rate, never by repeating the search; keep each blocking call well under the time left; write a
provisional answer.json as soon as a first checked answer exists and overwrite it after refinement
(`tools/finish_gate.py WS --keys ...` checks it).

## Loud pitfalls (MF6 stops)

### P12 Fit log10 K, not K

calib2 from four starts: log10 K converged to (4.93, 17.28) from (1, 1), (100, 100), (0.5, 50)
and (50, 0.5) (8-17 evaluations). Linear K from (1, 1) converged in 16 evaluations, but from the
other three starts the first steps went to K ≤ 0 ((−39.7, 122.3), (0.95, −4.3e-4), (−10.4, 14.1))
after 3-13 runs: MF6 stops with "Hydraulic property K is <= 0" (gwf-builder P14); a loop that
ignores the status turns this into P1. Linear K also gives symmetric CIs that can include
negative values: K2 [8.96, 25.60] vs [10.67, 27.96] in log space. `fit(log_params=True)` is the
default.

## Notes

**Which check where.** In the loop: termination + fresh files every run (`run_mf6`, cheap). On
the base model before the loop and on the final model: `python skills_v2/tools/check_all.py WS`
(1-3 s per call; too slow and redundant for every iteration). check_iterate runs check_all on WS
unless `--no-check-all`.

**Confidence intervals.** With a known σ (synthetic or measurement error) the covariance is
(JᵀJ)⁻¹ of the weighted Jacobian and the CI uses z = 1.96; without σ it is s²(JᵀJ)⁻¹ with
Student t (n − k dof). Intervals are linear in log10 K, i.e. asymmetric in K. s = √(SSR/(n−k))
should be ≈ 1 with weighted residuals: calib1 0.788, calib2 0.855. The tests use the same model
for truth and fit (no structural error); with a different grid or a missing process expect s > 1
and biased estimates.

**Analytical inverses** (`tools_iterate`): `thiem_qmax(T, R, r, s)`, `dupuit_qmax(K, h0, R, r, s)`
(steady, circular boundary at R), `theis_qmax(T, S, r, t, s)` (transient, infinite aquifer).
The CHD island is a staircase circle; the model approaches Dupuit from below as dx → 0 (P5).

**Stream mode.** No analytical inverse; the steady depletion fraction (911.0 − 400.2)/677.7 =
0.754 ≤ 1 is a plausibility check, and check_sfr (through check_all) checks the reach balance.
