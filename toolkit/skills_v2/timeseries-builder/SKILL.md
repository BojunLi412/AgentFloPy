---
name: timeseries-builder
description: Build, run and check time-varying MODFLOW 6 input in FloPy — time series (TS) for pumping schedules, river-stage or CHD hydrographs and inflow concentrations, time-array series (TAS) for seasonal recharge, adaptive time stepping (ATS, also with GWT), and SPC/SPCA concentration files read by SSM. Also when to use stress periods instead. Load it with gwf-builder (and gwt-builder for SPC/ATS with transport).
---

# Timeseries builder

Template `reference/timeseries_template.py` (MF6 6.8.1, flopy 3.11.0), modes wel, rch, chd, ats, spc
(`--method STEPWISE|LINEAR|LINEAREND`, spc `--ats`); each passes `scripts/check_timeseries.py`, which
compares every step with MF6's rule and the budget volume / mass with the exact integral of the series.
Build the model with gwf-builder / gwt-builder (their pitfalls apply). Evidence: `details.md`.

**Units:** m and d. TS/TAS times are **simulation times** (0 = start of period 1), in the model time
unit. Rates m³/d (pumping < 0), recharge m/d, heads m, concentrations g/m³.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "pumps 400 m³/d on weekdays", daily / monthly rates | WEL row value = TS name, **STEPWISE**, value at the interval START | volume exact for any step (P1) |
| rates measured at points in time | TS **LINEAR** | step average, volume = trapezoid (P1) |
| "river stage hydrograph", "CHD head rises to 15 m" | RIV / CHD value = TS name, **LINEAREND** | heads are states (P2) |
| "seasonal / monthly recharge", recharge maps over time | `ModflowGwfrcha` + TAS (`recharge="TIMEARRAYSERIES name"`) STEPWISE | = monthly stress periods; LINEAR is not (P4) |
| "source concentration varies in time" | SSM FILEINPUT + SPC (list) / SPCA (RCHA) with a LINEAR TS/TAS, or a TS in the aux column | rows by ROW number (P10, P11) |
| "wells switch on/off", report at day 30 exactly | stress periods (end a period at each report time) | P7 |
| fast early change, long run, "automatic time steps" | ATS row per period; with GWT add ADV `ats_percel=1.0` | P5, P6, P8 |
| "check total pumped volume / injected mass" | `budget_term(cbc, "WEL", t0, t1, package=, node=)` at step ends | P9, P12 |
| schedule, interpolation or time origin not stated | **ask** (or STEPWISE from t = 0 and say so) | P1, P3 |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0; evidence in details.md)

- **P1 Silent. STEPWISE and LINEAR apply the step AVERAGE (volume exact); LINEAREND the END-of-step value.** Ramp series: LINEAREND +9.09 % (1-d steps), +11.1 % (1.667 d); template −8.64 % over 2.4-19.7 d (details.md P1).
- **P2 Silent. Heads and stages are states: use LINEAREND.** CHD 10→20 m over 5 d: LINEAR 11.0 at day 1 (series 12.0); STEPWISE 10.0 every step, last value never used (details.md P2).
- **P3 Silent. TS times are simulation times, not period-relative.** Period-2 schedule written from 0: rates −500/−400/−400 instead of −300/−200/−500, volume +30 % (details.md P3).
- **P4 Silent. TAS STEPWISE = stress periods; TAS LINEAR interpolates between months.** STEPWISE max |dh| 0.00 m; LINEAR V 1518.75 vs 1579.5 m³ (−3.8 %) (details.md P4).
- **P5 Silent. ATS needs one row per period; flopy iperats is 0-based; nstp/tsmult are ignored.** iperats=1 left period 1 as one 40-d step: t50 52.6 vs 40.48 d (+30 %) (details.md P5).
- **P6 Silent. ATS accuracy is dtadj (early) and dtmax (late); dt grows only with few outer iterations.** Theis 66 steps 0.95 % vs 15 steps 3.24 %; outer_maximum 4 → 99 848 steps at dtmin (details.md P6).
- **P7 Silent. ATS saved times are irregular: `value_at(time=40)` returned t = 45.5.** C 0.4967 vs 0.4711; end a period at each report time, check with `--report-times` (details.md P7).
- **P8 Silent. ATS ignores the transport Courant number unless ADV `ats_percel`.** Courant 20, t50 45.72 vs 40.48 d (+13 %); ats_percel 1: 63 steps, Courant 1.00 (details.md P8).
- **P9 Silent. Integrate budgets between step ENDS.** `budget_term` over 5-20 d cut steps: +2.44 % (STEPWISE) with every step exact (details.md P9).
- **P10 Silent. SPC rows follow the flow-package ROW; a row without SPC enters at C = 0.** 36 vs 48 g (−25 %), no message (details.md P10).
- **P11 Silent. Inflow C multiplies Q: LINEAR; Q and C both varying use the product of step averages.** C LINEAREND +1.25 %; Q and C TS −0.017 % (1-d), −0.43 % (5-d steps) (details.md P11).
- **P12 Silent. The GWT cbc lumps all SSM terms (CHD outflow too).** Net 41.809 vs 42.000 g injected; use `node=` or the .lst `package="SSM_WEL-1"` (details.md P12).
- **P13 Loud. The series must cover [0, t_end]; no extrapolation.** "Error encountered while performing integration for time series"; 1e-5 d short failed, 1e-9 d ran (details.md P13).
- **P14 Loud. A TS name replaces a number; case-insensitive; a typo stops MF6.** "Pump_A" vs "PUMP_a" ran; "Expected numeric value or time-series name, but found 'p3'" (details.md P14).
- **P15 Loud. One method and one sfac per name (or `*_single`).** A single flopy methodrecord: "Unknown interpolation method"; sfac 2 → −3000 vs −1500 m³ (details.md P15).
- **P16 Loud. TAS: READASARRAYS only, no LINEAREND.** Short TAS: "Required block "TIME" not found"; LINEAREND: "Unknown interpolation method" (details.md P16).
- **P17 Loud. ATS dtadj must be 0 or ≥ 1; dtfailadj ≤ 1 never retries.** dtfailadj 5 retried 5 → 0.008 d and ran; 1 → "Simulation convergence failure" (details.md P17).
- **P18 Loud. flopy SSM fileinput is `("WEL-1", "wel.spc")`; one block per package; maxbound ≥ rows.** With "SPC6": 'Could not open "SPC6"'; MAXBOUND 1 < NBOUND 2 stops (details.md P18).

## 3. Workflow

1. **Restate** in one block: every schedule as a table of (simulation time, value) with units, the
   interpolation (rates STEPWISE/LINEAR, states LINEAREND), the report times, stress periods vs TS
   (§1), ATS bounds, and the gwf/gwt model block. Extend each series to t_end (P13).
2. **Copy the template** with the mode that fits: wel (schedule), rch (TAS), chd (hydrograph),
   ats (adaptive steps), spc (concentration; `--ats` with transport). Keep OC BUDGET/HEAD ALL and the
   `PITFALL` comments that apply.
3. **Check:** `python skills_v2/tools/check_all.py WS` (runs check_timeseries + gwf/gwt checks).
   Options: `--pass "timeseries:--report-times T1 T2"` (always with ATS), `--pass "timeseries:--ref
   REFWS"` (ATS vs a fixed fine-step twin), `--tol PCT` only if Q and C both vary (P11).
   A FAIL is fixed or reported.
4. **Read** with `skills_v2/tools/mf6_read.py`: `budget_term(cbc, "WEL", t0, t1, package="WEL-1",
   node=N)` (volume, at step ends, P9), `budget_term(gwt.lst, "WEL", t0, t1, package="SSM_WEL-1")`
   (mass, P12), `series_at` / `value_at(time=)` only at saved times (P7). Series values the way MF6
   uses them: `tools_timeseries.step_value(read_ts(f)[NAME], t0, t1)`, `series_integral(...)`.
5. **Report:** volume / mass from the budget vs the series integral (%), the interpolation and why,
   steps per period and dt range under ATS, max Courant with GWT, and the check results.

## 4. Hand-offs

- Aquifer, wells, RIV/CHD setup → gwf-builder; transport, SSM sources, Courant → gwt-builder.
- TS in MAW/SFR/LAK/UZF rows (rate, inflow, stage) → their skills; check_timeseries does not compare
  those outputs (it reports "not checked"); use the package budget.
- Time-varying K or storage (TVK, TVS), multi-model ATS: not tested here; say so.
