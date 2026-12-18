# Timeseries builder: details

Evidence for every pitfall in SKILL.md §2 (same numbers), plus longer notes. All tested on
MF6 6.8.1 / flopy 3.11.0 (Python 3.12).

**Template:** `reference/timeseries_template.py`, five modes (wel, rch, chd, ats, spc; `--method`
for wel/rch/chd, `--ats` for spc), each passing `scripts/check_timeseries.py`. `scripts/selftest.py`
runs them all plus five negative controls. Readers: `tools_timeseries.py` (read_ts, read_tas,
step_value, series_integral, read_ats, ats_log).

**Test setups behind the numbers below unless stated:**
- *box*: 11 × 11 cells of 10 m, one confined layer 0-10 m, K = 10 m/d, Ss = 1e-5 1/m, CHD 20 m on
  the perimeter, well in the centre, transient, OC HEAD/BUDGET ALL.
- *ramp series*: TS times 0..5 d, values −100, −300, −200, −500, −400, −400 m³/d; 5 d simulated with
  5, 7 or 3 equal steps (1, 0.714, 1.667 d).
- *Theis*: 41 × 41 graded grid (10 m core, ×1.3 outwards, ~4.8 km each side), T = 100 m²/d,
  S = 1e-4, Q = −500 m³/d, 10 d; reference 10 000 fixed steps of 0.001 d (s(50 m, 10 d) = 3.56748 m).
- *column*: 1 row × 100 cells of 1 m, porosity 0.3, injection 0.3 m³/d at cell 1 (v = 1 m/d), CHD at
  the end, α_L 0.5 m, TVD, 60 d; reference 600 steps of 0.1 d (t50 at x = 40.5 m: 40.484 d).
- *spc column*: 2 rows × 50 cells of 1 m, two wells injecting 0.3 m³/d, 20 d. Well 1 inflow
  C(t) = LINEAR 0 → 10 (t = 10 d) → 4 g/m³ (t = 20 d), well 2 C = 2: ∫Q·C = 36 + 12 = 48 g.

**Units:** m and DAYS. TS / TAS times are in the model time unit and are SIMULATION times.

## MF6 semantics in one table (tested)

| interpolation | value used over a time step [t0, t1] | TS | TAS | right for |
|---|---|---|---|---|
| STEPWISE | time average of the step function (v_i holds on [t_i, t_i+1); the last value is never used) | yes | yes | rates given per interval (monthly pumping, daily rates) |
| LINEAR | time average of the linear interpolant | yes | yes | rates sampled at points, concentrations of inflows |
| LINEAREND | linear interpolant **at t1** | yes | **no** (stops MF6) | states: CHD head, river stage, GHB/DRN elevation |

The averages are exact integrals: with STEPWISE or LINEAR the volume over the run equals the series
integral for any step length, aligned or not (P1). sfac multiplies the result.

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 Rates: STEPWISE / LINEAR apply the step average, LINEAREND the end-of-step value

Ramp series, WEL rate from `budget_term(cbc, "WEL", 0, 5)` vs the exact integral of the series:

| method | 5 steps (1 d) | 7 steps (0.714 d) | 3 steps (1.667 d) | exact |
|---|---|---|---|---|
| STEPWISE | −1500.000 | −1500.000 | −1500.000 | −1500.0 |
| LINEAR | −1650.000 | −1650.000 | −1650.000 | −1650.0 |
| LINEAREND | −1800.000 (+9.09 %) | −1744.898 (+5.75 %) | −1833.333 (+11.11 %) | −1650.0 |

Per-step rates (7 steps, STEPWISE): −100, −220, −280, −200, −440, −460, −400: the averages of the
step function over each 0.714 d step. Template wel mode (daily weekday/weekend schedule, steps of
2.4 and 2.571 d that do not line up with the days): STEPWISE −10 375.000 = series, LINEAR −10 425.000
= series, LINEAREND −10 456.041 vs −10 425.000 (+0.30 %) over 0-30 d and −8.64 % over the step ends
2.4-19.714 d. Use STEPWISE when a rate is given per interval (assign it at the interval START),
LINEAR when rates are point samples; never LINEAREND for a rate.
**Detect:** check 5 (`volume ... = integral of the series`) FAILs.

### P2 Heads and stages are states: use LINEAREND

1 × 3 strip, CHD head TS 10 m (t = 0) → 20 m (t = 5 d), 5 steps of 1 d. Head of the CHD cell at the
end of each step: LINEAR 11, 13, 15, 17, 19 (the step averages: half a step behind the series);
LINEAREND 12, 14, 16, 18, 20 (the series at the end of the step, what the implicit step represents);
STEPWISE 10, 10, 10, 10, 10 (the value 20 at the last time is never used). Template chd mode
(flood wave 10 → 12 → 15 → 11 → 10 m, 2-d steps): at t = 4 d LINEAREND 11.6000 = series, LINEAR
11.2000, max lag 0.60 m; RIV stage lag with LINEAR 0.05 m.
**Detect:** check 4 compares the CHD cell head with the MF6 step value; LINEAR/STEPWISE on a head or
stage column is a WARN with the lag.

### P3 TS times are simulation times, not period-relative

Box, period 1 (2 d) WEL −100, period 2 (3 d) WEL row linked to TS `p2` with an intended schedule of
−300, −200, −500 m³/d for days 1-3 of period 2. Written with simulation times
(0, 2, 3, 4, 5): V[2, 5] = −1000.0, rates −300, −200, −500. Written period-relative (0, 1, 2, ...) and
padded to t = 5 so that MF6 accepts it: rates −500, −400, −400, V[2, 5] = −1300.0 (+30 %), Normal
termination. Unpadded it is loud (P13). With two periods the same TS (absolute times) gave exactly the
one-period result (−1500.000): the link carries over period boundaries.
**Detect:** not detectable from the files; restate the schedule with simulation times.

### P4 TAS LINEAR is not "monthly stress periods"

Box, RCHA READASARRAYS + TAS, 4 × 30 d, recharge 1, 3, 2, 0.5 mm/d (×1e-3 m/d), 12 steps of 10 d.
STEPWISE TAS = stress periods exactly: rates 8.1, 24.3, 16.2, 4.05 m³/d, V = 1579.5 m³ for both.
LINEAR TAS interpolates between the monthly values: rates 10.8, 16.2, 21.6, 22.95, ... and
V = 1518.75 m³ (−3.8 %, the trapezoid of the series). Template rch mode (12 months, two zones):
STEPWISE max |dh| vs the 12-period twin 0.00 m and V 6048.000 = 6048.000; LINEAR V equal by the
symmetry of the series (first = last month) but heads differ by 1.01e-2 m. TAS sfac 0.001 with
values in mm/d gave the same 1579.5 m³. Recharge on CHD cells is not applied (81 of 121 cells
recharged), so integrate over the non-CHD cells.
**Detect:** check 4/5 compare every RCHA cell and the volume with the TAS.

### P5 ATS: one row per period; flopy iperats is 0-based; nstp/tsmult ignored

Column, periods 40 d + 20 d. ATS row for period 1 only (`maxats=1`): period 2 ran its 4 fixed 5-d
steps (Courant 5). flopy `iperats=1` meant as "period 1" is written as 2: period 1 then ran ONE 40-d
step (Courant 40), t50 52.606 d vs 40.484 d (+30 %), C(40.5 m, 60 d) 0.6027 vs 0.9911. In an ATS
period nstp and tsmult are ignored (nstp 7 gave 15 steps). ATS restarts at dt0 in every period.
**Detect:** check 7 WARNs for periods without an ATS row; with GWT its Courant check FAILs (max Courant 40
in the iperats=1 run, 5 with the row missing for period 2, although ats_percel = 1).

### P6 ATS step control: dtadj, dtmax, and outer_maximum

Theis, error of s(50 m) vs the 10 000-step reference:

| setting | steps | max error t ≥ 0.1 d | error at 10 d |
|---|---|---|---|
| fixed 1000 × 0.01 d | 1000 | 0.89 % | −0.01 % |
| fixed 40, tsmult 1.2 | 40 | 0.96 % | −0.61 % |
| fixed 20 × 0.5 d | 20 | 9.29 % | −0.35 % |
| ATS dtmax 0.25, dtadj 1.2 | 66 | 0.95 % | −0.16 % |
| ATS dtmax 0.1, dtadj 1.2 | 121 | 0.95 % | −0.07 % |
| ATS dtmax 0.5, dtadj 1.5 | 34 | 2.03 % | −0.32 % |
| ATS dtmax 2, dtadj 2 | 15 | 3.24 % | −1.17 % |
| ATS dt0 0 (starts at dtmin), dtmax 2, dtadj 2 | 22 | 3.04 % | −1.10 % |
| ATS dt0 0.001, dtadj 0 | 10 000 | (this is the reference: dt stays dt0) | 0 |

dtadj sets the early error, dtmax the late error; on a linear problem ATS behaves like a geometric
tsmult. Template ats mode (1 d + 9 d, dtmax 0.25, dtadj 1.2): 92 steps vs 400 fixed steps of the
twin, s(50 m, 10 d) 3.5621 vs 3.5668 m (Theis 3.6220: the CHD edge at ~4.8 km), max |dh| 0.227 % of
the head range; coarse (dtmax 2, dtadj 2): 25 steps, 0.955 % (FAIL at `--ref-tol 0.5`).
dt only grows while the solver converges in few outer iterations relative to IMS outer_maximum
(MF6 prints "ATS: SLN_1 submitted a preferred time step size"). Unconfined 21 × 21 box, well −100 m³/d,
dt0 5 d, dtmin 1e-4, dtmax 5, dtadj 2, dtfailadj 5, 10 d: outer_maximum 4 → 99 848 steps (dt pinned at
dtmin; 2.6 GB budget file, 357 MB heads, 317 MB .lst), 6 → 11 323, 10 → 1 108, 50 → 5 steps; all
"Normal termination".
**Detect:** check 7 reports steps per period and WARNs when > 10 % of the steps sit at dtmin, on
dtadj = 0, and above 20 000 steps; `--ref REFWS` compares with a fixed-step twin.

### P7 Under ATS the saved times are not round numbers: read by time

Column with ATS (dt0 0.1, dtmax 20, dtadj 2): saved times 0.1, 0.3, 0.7, 1.5, 3.1, 6.3, 12.7, 25.5,
45.5, 60. `value_at(..., time=40)` silently returned the record at t = 45.5 (C = 0.4967; reference at
40 d 0.4711; linear interpolation 0.4009); with ats_percel 1 the nearest record was t = 40.5 (0.4835).
Ending a stress period at 40 d made t = 40.0 a saved time (ATS cuts the last step to the period
end). Template ats mode: periods 1 d + 9 d, t = 1 d saved exactly; t = 2 d is not (nearest 1.98407).
**Detect:** `--report-times T ...` (check 8) FAILs when T is not a saved time.

### P8 ATS with GWT: steps are shared, Courant is not limited unless ADV ats_percel

GWF and GWT always had identical saved times (one TDIS). Column, ATS dt0 0.1, dtmax 20, dtadj 2:

| run | steps | max Courant | t50 (d) | C(40.5 m, 60 d) |
|---|---|---|---|---|
| fixed 600 × 0.1 d (reference) | 600 | 0.10 | 40.484 | 0.9911 |
| fixed 60 × 1 d | 60 | 1.00 | 40.875 | 0.9686 |
| fixed 12 × 5 d | 12 | 5.00 | 42.308 | 0.8536 |
| ATS, no ats_percel | 10 | 20.00 | 45.719 (+13 %) | 0.7179 |
| ATS, ats_percel 1.0 | 63 | 1.00 | 40.872 | 0.9690 |
| ATS, ats_percel 0.5 | 122 | 0.50 | 40.669 | 0.9824 |

Template spc --ats (dtmax 10): ats_percel 1 → 23 steps, Courant 1.00; no ats_percel → 8 steps,
Courant 7.30 (FAIL). The injected mass stays exact (48.000 g) either way: only the plume shape suffers.
**Detect:** check 7 computes the max Courant number from DATA-SPDIS and the MST porosity (DIS).

### P9 budget_term over [t0, t1] is exact only when t0 and t1 are step ends

Budget rates are step averages. Template wel mode: over the step ends 2.4-19.714 d the budget equals the
series (STEPWISE −5511.429, LINEAR −5367.806); over 5-20 d, which cuts steps, +2.443 % (STEPWISE) and
+1.403 % (LINEAR) although every step is exact.
**Detect:** compare at step ends (`TS.step_bounds(cbc)`), or end stress periods at the report times.

### P10 SPC rows are numbered by the flow-package row; a missing row means C = 0

spc column, SPC file with `maxbound=2` but only the row of well 1: well 2 entered at C = 0 with no
message: injected 36.0000 vs 48.0000 g (−25 %). The row number (bndno, 0-based in flopy, 1-based in the
file) is the position in the WEL period block, not the cell. With `maxbound=1` and 2 WEL rows MF6
stops (P18).
**Detect:** check 6 FAILs when a flow row has no SPC concentration.

### P11 Inflow concentrations multiply Q: use LINEAR; Q and C varying together are approximated

spc column, 1-d steps: C LINEAR 48.0000 g = ∫Q·C; C LINEAREND 48.6000 g (+1.25 %). When Q is a TS too
(LINEAR 0.1 → 0.5 m³/d) MF6 multiplies the two step averages: well 1 38.6600 vs ∫Q·C 38.6667 g
(−0.017 %) with 1-d steps, 38.5000 (−0.43 %) with 5-d steps. SPCA + TAS on RCHA (10-d steps, both
LINEAR): −0.069 %. A TS in the WEL aux CONCENTRATION column (SSM SOURCES AUX) gave the same 48.0000 g
as SPC: SPC is for concentrations that live in the transport model (FMI runs, RCHA arrays via SPCA).
(A symmetric series hides the LINEAREND error: a triangle 0 → 10 → 0 with aligned steps gave the exact
mass; the error is Δt·(C_end − C_start)/2 for aligned linear pieces.)
**Detect:** check 6 FAILs on LINEAREND (mass ≠ ∫Q·C) and WARNs when Q is itself a series.

### P12 The GWT budget file lumps every SSM term in one record

`budget_term(gwt.cbc, "SSM", 0, 20)` is the net of all SSM terms, including CHD outflow at the cell
concentration: spc column with 5-d steps 41.809 vs 42.000 g injected; selecting the well nodes
(`node=[1, 51]`) or `budget_term(gwt.lst, "WEL", 0, 20, package="SSM_WEL-1")` gives 42.000. In the
template the plume has not reached the CHD (net 47.99984 vs 48.0).
**Detect:** check 6 splits the SOURCE-SINK MIX record by package (node2 restarts at 1 per package).

## Loud pitfalls (MF6 or flopy stops)

### P13 The series must cover [0, end of simulation]

Ramp series cut at t = 3 for a 5-d run: "Error encountered while performing integration for time
series "PUMP" for time interval: 3.0000 to 4.0000" (STEPWISE and LINEAR), "Error getting value at time
4.00 for time series "PUMP"" (LINEAREND); a series starting at t = 1: "Error getting value at time
0.00"; same for CHD heads. A last time 1e-5 d short of the end failed, 1e-9 d short ran. There is no
extrapolation: repeat the last value at t_end.
**Detect:** check 3 (coverage) names the series and its time range.

### P14 A TS name replaces a number; names are case-insensitive; a typo is a read error

"Pump_A" in the TS file and "PUMP_a" in the WEL row ran (V −1500.000, identical). A name that is in no
TS file of that package: "Error in list input. Expected numeric value or time-series name, but found
'p3'". Each package reads only its own TS files (`pkg.ts.initialize(...)`, more with `ts.append_package`).

### P15 Several names in one TS file: one method and one sfac per name (or the *_single keywords)

flopy `interpolation_methodrecord="STEPWISE"` for two names writes `METHODS interpolation_method stepwise`:
"Unknown interpolation method: "INTERPOLATION_METHOD""; `sfacrecord=2.0` for two names writes one SFACS
value: "PRECISION from the following line: 'SFACS 2.00000000'". Use lists (`["STEPWISE","LINEAR"]`,
`[2.0, 3.0]` → −200, −600) or `interpolation_methodrecord_single="LINEAR"`, `sfacrecord_single=2.0`
(METHOD / SFAC for all names). sfac multiplies every value: sfac 2 → V −3000 vs −1500 m³ (convert
m³/s × 86 400 with sfac, keep the sign of the values).

### P16 TAS: READASARRAYS packages only, no LINEAREND, cryptic end-of-series error

TAS LINEAREND: "Unknown interpolation method: "LINEAREND"". A TAS whose last time (100 d) is before
the end (120 d): "Required block "TIME" not found. Found end of file instead." flopy prints "WARNING:
Time array series name ... not found in any time series file" when the package refers to the TAS
before `tas.initialize()`: harmless.

### P17 ATS dtadj < 1 or dtfailadj ≤ 1

dtadj 0.9: "DTADJ must be 0 or >= 1.0. Found 0.9000000 for ATS PERIODDATA". Unconfined box (P6) with
outer_maximum 4: without ATS "Simulation convergence failure occurred 1 time(s)"; ATS dtfailadj 5
retried 5 → 1 → 0.2 → 0.04 → 0.008 d ("Failed solution for step 1 and period 1 will be retried using
time step of ...") and finished; dtfailadj 1 → no retry, the same convergence failure.

### P18 SSM FILEINPUT and SPC sizes

flopy rows are `("WEL-1", "wel.spc")` or `("WEL-1", "wel.spc", "MIXED")` (keywords omitted).
`("WEL-1", "SPC6", "wel.spc")` is written `WEL-1 SPC6 FILEIN SPC6 MIXED`: 'Could not open "SPC6"';
a 4-tuple with FILEIN raises a flopy ValueError ("tuple of length 4 to structure with 3 fields").
The same package in SOURCES and FILEINPUT: "A package cannot be specified more than once in the SSM
SOURCES block". SPC `maxbound` 1 for 2 WEL rows: "MAXBOUND equal 1 and number of flow boundaries
(NBOUND) equal 2".

## Notes

**Stress periods vs time series.** Use stress periods when the boundary set changes (wells start or
stop, cells added) or a report time must be a saved time (P7); use a TS when only a value changes and
the schedule is finer than the steps you need (daily rates, hydrographs): the volume stays exact (P1)
and the period count stays small. A TS and a stress-period table are equivalent for rates when STEPWISE
times coincide with period starts (rch mode: max |dh| 0.00 m).

**flopy forms used (tested):**
```python
wel = flopy.mf6.ModflowGwfwel(g, stress_period_data={0: [[(0, 5, 8), "pump"]]}, pname="WEL-1")
wel.ts.initialize(filename="wel.ts", timeseries=list(zip(t, q)), time_series_namerecord="pump",
                  interpolation_methodrecord="LINEAR")                 # sfacrecord=... optional
rch = flopy.mf6.ModflowGwfrcha(g, recharge="TIMEARRAYSERIES rchseries", pname="RCH-1")
rch.tas.initialize(filename="rch.tas", tas_array={0.0: arr0, 30.0: arr1, ...},
                   time_series_namerecord="rchseries", interpolation_methodrecord="STEPWISE")
tdis = flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (9.0, 1, 1.0)])
flopy.mf6.ModflowUtlats(tdis, maxats=2, perioddata=[(0, 1e-3, 1e-5, 0.25, 1.2, 5.0),
                                                     (1, 1e-3, 1e-5, 0.25, 1.2, 5.0)])  # iperats 0-based
flopy.mf6.ModflowGwtadv(gwt, scheme="TVD", ats_percel=1.0)
flopy.mf6.ModflowGwtssm(gwt, fileinput=[("WEL-1", "wel.spc")])
spc = flopy.mf6.ModflowUtlspc(gwt, filename="wel.spc", maxbound=2,
                              perioddata={0: [(0, "CONCENTRATION", "cin"), (1, "CONCENTRATION", 2.0)]})
spc.ts.initialize(filename="spc.ts", timeseries=[(0, 0), (10, 10), (20, 4)], time_series_namerecord="cin",
                  interpolation_methodrecord="LINEAR")
spca = flopy.mf6.ModflowUtlspca(gwt, filename="rch.spca", concentration="TIMEARRAYSERIES cts")  # + spca.tas
```

**Check commands (template values):**
`python skills_v2/tools/check_all.py WS` runs check_timeseries.py when a TS6/TAS6/ATS6 entry or an SSM
FILEINPUT exists. Options: `--pass "timeseries:--ref WS/ref --report-times 1 10"` (ats mode),
`--pass "timeseries:--tol 0.5"` when Q and C both vary within steps and 0.5 % is acceptable.
