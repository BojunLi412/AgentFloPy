---
name: iterate-builder
description: Drive repeated MODFLOW 6 runs from Python for optimisation, calibration and sensitivity analysis — maximum or minimum pumping rate under a drawdown, concentration or streamflow constraint (bisection), fitting K zones to observed heads (scipy least squares with confidence intervals and identifiability), scaled sensitivities by finite differences, parallel runs. Load it on top of the model skills (gwf-, gwt-, sfr-builder, ...) whenever the answer needs more than one model run.
---

# Iterate builder

Template `reference/iterate_template.py` (MF6 6.8.1, flopy 3.11.0, scipy 1.18): modes drawdown,
plume (GWF+GWT), stream (SFR), calib1, calib2, sensitivity; each passes `scripts/check_iterate.py`
and check_all; `scripts/selftest.py` runs them plus 6 negative controls. Helpers: `tools_iterate.py`
(Runner, run_mf6, bisect_limit, scan, fit, multistart, sensitivities, step_scan, run_parallel,
analytical inverses). Build the model with its own skill first; its pitfalls still apply.
Evidence and test setups: `details.md`.

**Units:** m and d. Q in m³/d (WEL q < 0 pumps); K in m/d; C in g/m³; σ of observations in m.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "max pumping so that drawdown at X stays ≤ s" | `bisect_limit(g, 0, Q_bad, s, xtol)`, g = drawdown `value_at` the point | P1, P5, P7, P10; compare `dupuit_qmax` / `thiem_qmax` / `theis_qmax` |
| same, confined, no head-dependent boundaries | one run at Q = 1, Qmax = s/s(1) (superposition) | linear only (P11) |
| "min rate to hold the water table below Z" | `bisect_limit` with x_bad < x_ok (finds a minimum) | sense `">="` / `"<="` per constraint |
| "keep the plume out of the supply well", C ≤ limit | `scan` Q first, then bisect on the FIRST bracket; g = `pumped_concentration` | C(Q) rises then falls (P4) |
| "stream flow at the gauge must stay ≥ Qmin" | bisection, g = `sfr_flow(ws, reach)` (1-based), sense `">="` | report the depletion fraction |
| "calibrate K", "fit to observed heads" | `fit(resid, p0, names, sigma=σ)` in log10 K | P2, P9, P12; `multistart` (P3) |
| "which parameters matter", "sensitivity" | `sensitivities(f, p, names, sigma, rel_step=0.01)` → dss, css | P2: check two steps |
| "uncertainty of the estimate" | `fit()` → `ci95`, `cond`, `corr` | not identifiable → say so (P9) |
| many independent runs (scan, Jacobian, Monte Carlo) | `Runner.clone(ws_i)` + `run_parallel` | one workspace per worker (P6) |
| limit, point, precision, σ or bounds not given | **ask**, or state the assumption | xtol no finer than the grid change (P5) |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0 / scipy 1.18.1; evidence in details.md)

- **P1 Silent. A failed run leaves output that looks valid.** Convergence failure writes FRESH unconverged heads (Qmax 974.61 vs 943.36, +3.3 %); a K < 0 stop keeps the previous heads; require Normal termination + new mtimes (details.md P1).
- **P2 Silent. The FD step must beat the solver closure.** scipy's 1.5e-8 step at dvclose 1e-8: dh/dlnK −0.437 vs −0.469 (−6.7 %); dvclose 0.1 biases ds/dQ −7.0 %; use 1e-2, dvclose ≤ 1e-6 (details.md P2).
- **P3 Silent. Several answers can fit (local minima, non-unique).** C = 0.45 mg/L fitted by Q = 69.31 and 216.61 m³/d, SSR ≈ 1e-16 both, depending on the start; use `multistart` (details.md P3).
- **P4 Silent. Bisection assumes a monotone response.** C(Q) peaks at 0.579 then falls as Ṁ/Q; naive [0, 1200] gave 1199.71 vs 66.41 m³/d; scan, then bisect the first bracket (details.md P4).
- **P5 Silent. Do not state precision beyond the grid accuracy.** Qmax 941.64 / 943.68 / 945.24 / 946.11 at dx 20 / 10 / 5 / 2.5 m (Dupuit 947.24): ±0.01 is meaningless; state ±2 m³/d (details.md P5).
- **P6 Silent. Parallel runs in one workspace collide.** 4 threads in one folder: 11/16 wrong values, 4 abnormal; one copy per worker (`Runner.clone`): 0/16 (details.md P6).
- **P7 Silent. Evaluate the constraint at the point, not the cell centre.** Cell-centre drawdown gave 933.59 vs 943.36 m³/d (−1.0 %); s at the point only 0.989 m; use `value_at(hds, grb, x, y)` (details.md P7).
- **P8 Silent. flopy `set_data` changes memory only; write the changed package.** Without `.write()` heads were 10.46475 m for K = 2, 8, 32; rebuild + write 0.95 s vs 0.009 s per run at 160 801 cells (details.md P8).
- **P9 Silent. Non-identifiable parameters still fit perfectly.** Obs only in zone 1: K2 → 2.5e7, RMS 0.0133 m, cond 2.4e5 vs 20.75; check `cond`, CI, css before reporting (details.md P9).
- **P10 Silent. Report the feasible end of the bracket, not the midpoint.** Midpoint 944.34 m³/d gives s 1.00071 > 1 m; `bisect_limit` returns `x` (feasible) and `x_beyond` (details.md P10).
- **P11 Silent. Superposition (one run) holds only for linear models.** Confined: 1 run 1450.82 vs bisection 1449.22 ±2, 12 runs (Thiem 1457.30); unconfined s/s(1) = 967.7 vs 943.36 (+2.6 %) (details.md P11).
- **P13 Silent. Budget the time before you loop: secant/`brentq`, one run per convergence check, a provisional answer.json first.** HPK02: 4 bisections × 13 runs (one grid 10.7 min/run) were killed at 120 min with the right answer on disk at minute 19; secant: 5 runs, 5.7 min (details.md P13).
- **P12 Loud. Fit log10 K, not K.** Linear K stepped to K ≤ 0 from 3 of 4 starts: "Hydraulic property K is <= 0"; log K converged from all 4; CI K2 [10.67, 27.96] vs linear [8.96, 25.60] (details.md P12).

## 3. Workflow

1. **Restate** in one block: the decision variable (Q, K zones, ...) and its range, the constraint
   or observations (point x, y from the south edge, limit, σ), the model (from its own skill), the
   stated precision (P5), and how the answer is checked (analytical inverse, truth, mass balance).
2. **Build once** with the model skill; run the base model and `python skills_v2/tools/check_all.py WS`.
3. **Copy the template** with the mode that fits (drawdown, plume, stream, calib1, calib2,
   sensitivity). Keep `Runner` (termination + mtime per run, P1; writes only changed packages, P8),
   `IterLog` (iterate_log.json) and the `finish()` rerun at the answer in WS, plus the PITFALL comments.
4. **Search:** linear model → superposition (P11); else scan when the response may turn (P4), then
   `bisect_limit` with xtol ≥ the grid change (P5); fit in log10 with σ and rel_step 1e-2 (P2, P12),
   `multistart` (P3); sensitivities at two steps.
5. **Check:** `python skills_v2/iterate-builder/scripts/check_iterate.py WS` (every run normal and
   fresh, check_all on the final model, constraint active and violated one step beyond, recomputed
   from the final model, monotone, analytical; calibration: s, cond, CI, truth with `--truth`), then
   `python skills_v2/tools/check_all.py WS` with the model skill's analytical `--pass` options.
   In the loop itself only termination + fresh files: check_all costs 1-3 s per call.
6. **Read** with `skills_v2/tools/mf6_read.py` inside `read(ws)`: `value_at` / `drawdown_at` (heads at a
   point), `pumped_concentration(ws, "WEL-1")`, `sfr_flow(ws, reach)`, `budget_term`, `maw_head`.
7. **Report:** the answer at the feasible end with its precision and the grid change ("Qmax = 943 ±2
   m³/d; 2 m³/d more exceeds 1 m"), the constraint value there, runs used, the analytical inverse;
   calibration: estimates with 95 % CI, s, cond, correlation, residuals; non-identifiable parameters
   named as such; the check results.

## 4. Hand-offs

- The model itself: gwf-builder (heads, wells), gwt-builder (concentration at a well), sfr-builder
  (gauge flow, depletion), maw-builder (well-bore drawdown limits), lak-/uzf-builder as needed.
- PEST/PEST++ or a regularised many-parameter calibration, pilot points, Monte Carlo at scale,
  the libmf6 API (in-memory runs without file writes): not tested here; say so.
- Transient constraints (drawdown at time t): read with `value_at(..., time=t)`; compare `theis_qmax`.
