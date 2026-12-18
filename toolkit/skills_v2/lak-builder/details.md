# LAK builder: details

Evidence for every pitfall in SKILL.md §2 (same numbers), plus longer notes. Tested on
MF6 6.8.1 / flopy 3.11.0 unless marked mf6io rule.

**Test setup unless marked otherwise ("tested" = the template grid):** 3 layers (10–5, 5–0,
0 to −20 m), 15 × 15 cells of 100 m, K = K33 = 10 m/d, a 3 × 3-cell lake (90 000 m²), bedleak
0.1 1/d.

**Template:** `reference/lak_template.py`, four modes (vertical, horizontal, transient, lkt),
each passing `scripts/check_lak.py`. `scripts/selftest.py` runs all four plus four planted
pitfalls that must FAIL the check (and the fixed twin of one that must pass).

**Units:** m and DAYS. `rainfall`, `evaporation` in m/d (a RATE, × lake surface area);
`runoff`, `inflow`, `withdrawal` in m³/d (a VOLUME per time); `bedleak` = K_bed / b_bed in 1/d;
lake `strt` and outlet `invert` are ELEVATIONS (m); LKT concentrations in any mass/m³ unit.

## Evidence behind the decision table

- Fixed lake level (CHD or GHB on the lake cells) has no lake water balance: tested, a LAK stage
  fell 0.32 m in a 60 d dry period (11.344 → 11.024 m, transient mode), which a CHD cannot.
- Lake as high-K cells (MODFLOW-2005 habit), only to reproduce an old model: tested (horizontal
  mode, K = 1e4 in the lake cells, RCH = P − E): cell head 8.364 vs LAK stage 8.377 m, but no bed
  resistance, no stage–volume curve, no evaporation limit, no lake budget.
- Closed-basin lake: steady, the stage rises until leakage = P − E + runoff (tested
  360 = 450 − 90 m³/d); transient: dV/dt = P − E + runoff + inflow − withdrawal + aquifer
  exchange (check 3).
- Outlet to a stream: tested outlet → MVR → SFR reach 1, LAK TO-MVR −0.543 = SFR FROM-MVR
  +0.54 m³/d. Stream into the lake: SFR → MVR → LAK (receiver id = lake number, mf6io rule).

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 Connection type sets the geometry

`VERTICAL`: the lake sits ON the cell; the lake bottom is that cell's TOP and the connection is
active only while the stage is above it; C = A_cell / (1/bedleak + 0.5·b_cell/K33) (tested 975.6
m²/d per 100 × 100 m cell = the `conductance` obs). `HORIZONTAL`: through the side face, K11,
needs `connlen`, `connwidth` (P4). Side neighbours typed `VERTICAL` by mistake: lateral exchange
silently 0 (tested horizontal geometry: Qh 40.25 → 0 m³/d, stage 8.405 → 8.424 m).
`EMBEDDEDH/V` = a lake inside one cell: nlakeconn = 1 and a lake table required (loud, P15).

### P2 Remove the cells the lake occupies (`idomain = 0`)

Kept active, lake and aquifer share the same space; no error or warning. Tested horizontal
geometry: steady stage 8.4052 → 8.3933 m, Qh 40.25 → 36.93 m³/d; transient 100 d: aquifer
exchange 126.2 → 86.9 m³/d (−31 %), stage at 5 d 8.897 → 8.822 m. For a lake ON the model top
(vertical mode) nothing is removed.

### P3 `bedleak` is a leakance K_bed/b_bed (1/d), not K

Steady closed lake (CHD 11.5 m, P − E fixed so leakage = 360 m³/d): bedleak 0.01 → stage
12.252 m (C 99.75 per cell), 0.1 → 11.888 m (975.6). Passing K_bed = 0.1 m/d for a 10 m thick
bed is that 10× error. `"NONE"` and 3e30 are identical (no bed, C = A·K33/(0.5·b) = 40 000 per
cell, stage 11.844 m); NONE only adds a deprecation WARNING. bedleak 0 disconnects the lake:
steady P − E cannot leave, LAK table 133 % (caught by check 2).

### P4 HORIZONTAL `belev/telev`, `connlen`, `connwidth`

`belev = telev` (e.g. both 0) → MF6 uses the full cell (bottom..top); a window cuts the exchange
(tested belev 8, telev 10 with stage 8.42: Qh 40.25 → 4.55 m³/d). `connlen` = lake edge → cell
centre (DELR/2), `connwidth` = shared face (DELC). With no bed (NONE) C ∝ connwidth/connlen:
connlen 1 / 50 / 100 m → Qh 327 / 78 / 44 of 360 m³/d; connwidth 50 with connlen 50 = connwidth
100 with connlen 100 (43.66 both). With bedleak 0.1 the bed dominates (56.6 / 40.3 / 31.1).

### P5 Lake `strt` is an ELEVATION

A depth below the lake bottom starts the lake EMPTY. Tested transient mode, strt 1 (a "1 m
deep" lake) vs 11: stage 10.033 vs 11.015 m at 2 d, volume 68 058 vs 120 946 m³ at 60 d. Steady
state: strt does not matter (8, 11, 15 → 11.8883). check_lak fails when strt < the lake bottom.

### P6 Default geometry vs lake tables

Without a table: surface area = sum of the VERTICAL connection cell areas, constant above the
bottom (tested 90 000 m² in both modes; HORIZONTAL connections add no area), V = area × (stage −
bottom). With a table, area and volume come from it (rain 37.9 vs 180 m³/d at stage 10.42 m,
bowl-shaped table) but the vertical conductance does NOT (8780.5 m²/d in both): the tested lake
emptied in ~30 d vs 10.01 m at 100 d without a table; a table with zero area at the bottom can
never be refilled by rain. Tables: `ntables`, `tables=[(0, "lake.tab")]`, `ModflowUtllaktab`
(P18).

### P7 Rates vs volumes

`rainfall=450` meant as m³/d is read as 450 m/d: stage 43 700 m, inflow 4.05e7 m³/d, 0 %
discrepancy (caught by check 4, `--max-depth`). `runoff=0.005` meant as m/d adds 0.005 m³/d:
stage 11.403 vs 11.888 m and the lake turns from losing to gaining. `evaporation` is a MAXIMUM:
the default solver cuts it to the water available (tested: 180 = rainfall when the lake is
dry, 0 without rain).

### P8 The lake stage is not in the head file

idomain-0 lake cells hold 1e30; under a lake on the model top the head is the aquifer's (tested
8.42 under a stage of 10.041). Read the stage file (`lak_stage(ws, lake)`, `lak.output.stage()`,
or `HeadFile(..., text="STAGE")`) or the `stage` obs. A DRY lake is −1e30 in the stage file
(`lak_stage` returns nan) but the lake BOTTOM (10.0) in the obs csv.

### P9 Leakage and storage signs, the perched cap, and how well the LAK budget closes

Leakage: lake budget file GWF term: + = aquifer → lake. GWF `.cbc` LAK term: + = lake →
aquifer. obs `lak`: + = lake → aquifer (tested +89.99 while the lake file says −89.99; reversed
in transient). Head below the connection bottom → Q = C·(stage − bottom), independent of the head
(tested 8780.5 × 0.041 = 360 m³/d with heads 8.35–8.42 under a bottom of 10). check 5 applies
this rule to every connection and step.

Storage: the lake budget STORAGE term and obs `storage` are **negative while the lake gains
volume** (+ = water released from lake storage into the lake balance). Tested transient mode,
wet period: obs `storage` −668.97 m³/d at 2 d and −647.18 at 4 d while the volume rose 91 337.9 →
92 632.3 m³; dry period +374.10 / +367.54 m³/d while it fell. So dV/dt = −STORAGE.

Closure: dV = −∫STORAGE dt closes exactly against the VOLUME column, but the other LAK budget
terms (GWF, rainfall, evaporation, runoff, withdrawal, ...) close only to about 1e-5 relative:
tested transient mode, dry period (60–120 d): dV = −28 834.87 m³ from the volumes and from
−STORAGE, while the sum of the other terms gives −28 835.17 m³ (0.3 m³ in 28 835 m³). Expect that
residual (solver tolerance), not an error; check 3 uses 1e-3 and 1 % tolerances.

| Source | + means |
|---|---|
| LAK budget file `GWF`, `lak_exchange(ws)` (into="lake") | aquifer → lake |
| GWF `.cbc` `LAK`, obs `lak`, `lak_exchange(ws, into="aquifer")`, `budget_term(gwf.cbc, "LAK")` | lake → aquifer |
| LAK budget `STORAGE`, obs `storage` | lake volume decreasing (release) |
| other LAK budget terms, `budget_term(lak.bud, term)` | into the lake |

### P10 The 6.8.1 `implicit` option gave wrong answers with Normal termination

The default substitution solver was right in all three:
(a) lake ends perched and the aquifer STARTS at or above the lake bottom (e.g. IC = land
surface): stage stuck at the bottom, exchange 0 instead of 90 m³/d (template geometry); the GWF
model budget reads 0 %, only the LAK table (66.7 %) shows it;
(b) with the MILU preconditioner (MODERATE's `relaxation_factor=0.97`): 167 cells HDRY, layer-3
head −107 m with CHD 8 m, model budget 200 %; `relaxation_factor=0` fixed it;
(c) a drying lake kept evaporating at the full 4 500 m³/d from zero volume (LAK 200 %), 169
cells went dry. check_lak catches all three (checks 2, 3, 4).

### P11 Outlets

WEIR/MANNING equations are in seconds: without `time_conversion=86400` (DAYS) the weir passed
0.583 instead of 127.8 m³/d (stage 11.361 vs 11.203 m). In flopy the outlet `lakeout` is
0-based: external = **−1** (written as 0); passing 0 writes lake 1, the lake drains into itself
(convergence failure). MVR: a LAK provider id is the OUTLET number, a LAK receiver id is the
LAKE number (mf6io rule). To a stream: `mover=True` on LAK and SFR + `ModflowGwfmvr`.
check_lak FAILs a WEIR/MANNING outlet whose TIME_CONVERSION is not the seconds of the TDIS time
unit; with TDIS UNDEFINED it gives INFO when the factor fits a unit (86400 = days) and WARN when
there is none. A lake without such outlets does not use the time unit (INFO).

### P12 LKT is its own model of the lake

GWT IC never reaches the lake: GWT strt = 100 everywhere with LKT strt 0 → lake C 0.54 → 18.5
instead of 98.5 → 84.9 (lkt mode). Lake C is not in the GWT .ucn (the cell under the lake: 0.40
vs lake 84.9): set LKT `concentration_filerecord` (check_lak WARNs without it: a missing output,
not a model error, but the lake C must then come from an LKT OBS). Unset rainfall/runoff/evaporation C are 0
(all omitted: 83.74 vs 84.88). Evaporation C > 0 is removed at up to the lake C, so solute stops
concentrating (evaporation C = 1000: 62.4 vs 84.9 at 120 d). Pure-water evaporation = C 0.
A GWT model without LKT: lake water that leaks to the aquifer enters it at C = 0 (check_all
notes it).

### P13 OC `printrecord=[("BUDGET","ALL")]`

Prints the LAK table every step; check 2 needs it (the LAK table is the only place P10a shows).

### P21 LENGTH_CONVERSION for a model in feet

The outlet equations use g = 9.81 m/s² (and Manning n in s/m^(1/3)); TIME_CONVERSION and LENGTH_CONVERSION
convert them, MF6 does not read the TDIS / DIS unit labels (mf6io: 3.28081 for feet, 100 for centimetres).
Tested (`tools/audit_evidence/exp_lak_sfr_units.py`: one lake on a 3 × 3 cell model, bedleak 1e-6 1/d,
2000 m³/d inflow, one WEIR outlet 4 m wide, run 20 d to equilibrium): metres + days without
TIME_CONVERSION: 3.98 m over the crest after 20 d and still rising (57 of 2000 m³/d leaving) vs 0.0218 m
with 86400 (hand weir equation 2000.3 m³/d); the same model in feet with TIME_CONVERSION 86400 only:
0.106 ft over the crest vs 0.0714 ft with LENGTH_CONVERSION 3.28081 (hand check 70 639 vs 70 627 ft³/d).
bench3: the HHT05 reference had no TIME_CONVERSION (`review/shared_failures.md`, stage 20.61 vs 18.32 m).
Detect: `tools/audit_defaults.py` rule lak-sfr-units FAILs a conversion that does not match TDIS
TIME_UNITS / DIS LENGTH_UNITS (check_lak FAILs the time part too).

## Loud pitfalls (MF6 or flopy stops with an error; the check script prints the ERROR REPORT)

### P14 obs `lak` / `conductance` with an integer id need `id2` = iconn

"For observation type LAK, ID given as an integer ... ID2 (iconn) is missing". Use a boundname
to sum the lake.

### P15 Connection data

belev < cell bottom → "belev FOR LAKE 1 HORIZONTAL CONNECTION 10 MUST BE >= cell bottom";
telev > cell top → "... MUST BE <= cell top"; HORIZONTAL connlen 0 → "connection length
(connlen) ... MUST BE > 0"; EMBEDDEDH with 21 connections → "nlakeconn FOR LAKE 1 EMBEDDED
CONNECTION 2 EXCEEDS 1".

### P16 The default lake solver converges linearly, slower as coupling grows

Steady outer iterations (vertical, CHD 11.5 m): bedleak 0.1 → 97, 1 → 734, NONE → > 3000;
horizontal geometry → 103. MODERATE allows 50 and COMPLEX 100, so "Simulation convergence
failure". The template sets `outer_maximum=500`. A transient run of the same lake failed too.
`implicit=True` converged in 2–6 iterations: use it only with IMS SIMPLE (or
`relaxation_factor=0`), `linear_acceleration="BICGSTAB"`, aquifer IC below the lake bottom if it
can perch (P10), and check_lak must PASS.

### P17 `implicit` with CG

"MODEL GWF PRODUCES AN ASYMMETRIC COEFFICIENT MATRIX, BUT THE CONJUGATE GRADIENT METHOD WAS
SELECTED. USE BICGSTAB INSTEAD."

### P18 flopy 3.11 `tables` takes `[(ifno, filename)]`

Although the docstring lists `(ifno, tab6, filein, tab6_filename)`; the 4-tuple raises
MFDataException.

### P19 LKT wiring

Wrong `flow_package_name` → "Could not find flow package with name LAK-X" (omitted → it looks
for its own pname); no SSM → "Flow model has boundary packages, but there is no SSM package";
LAK listed in SSM → "Auxiliary name cannot be found: CONCENTRATION" (LKT, not SSM, carries lake
solute); flopy rejects `ModflowGwtssm(sources=[])`, so give the CHD an aux.

### P20 MVR provider id out of range

"Provider ID < 1 or greater than package size".

Always call `run_simulation(silent=True, report=True)` and show the buffer tail on failure.

## Notes

### Checks (`scripts/check_lak.py`, run by `tools/check_all.py`)

```bash
python skills_v2/tools/check_all.py WS      # all checks, default options
python scripts/check_lak.py WS --expect steady
python scripts/check_lak.py WS --expect transient --smin 9 --smax 13
python scripts/check_lak.py WS --expect transient --gwt trans --cmin 0 --cmax 100   # with LKT
python scripts/selftest.py                  # after changing the template, flopy or MF6
```

Add `--allow-dry-lake` only when a dry lake is the expected answer. check_lak checks only the
first LAK package of a model. Without the LAK budget or stage file (or with an empty one) the lake
balance, stage and leakage checks are [SKIP]ped; the TDIS time unit only matters for WEIR/MANNING
outlets (P11). `--time-units UNIT` FAILs a TDIS unit other than UNIT, only when you pass it.

### Sizing

Check P − E + runoff against what the bed can pass: Q ≈ C_total·(stage − h); C per vertical cell
= A/(1/bedleak + 0.5·b/K33). Start aquifer heads below the lake bottom if the lake may perch.
Keep `outer_maximum` high (P16).

### Not tested

Streams (SFR) beyond the LAK → MVR → SFR outlet route, UZF, MAW with lakes, LKE (lake
temperature).
