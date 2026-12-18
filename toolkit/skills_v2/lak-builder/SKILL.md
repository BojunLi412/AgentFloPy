---
name: lak-builder
description: Build, run and check MODFLOW 6 lakes in FloPy — the GWF LAK package (lake stage as an unknown, lake–aquifer leakage, rainfall/evaporation/runoff/withdrawal, closed-basin lake water balance, outlets to streams via MVR/SFR) and its GWT counterpart LKT (solute in the lake). Use on top of gwf-builder (the aquifer) and gwt-builder (aquifer transport).
---

# LAK builder

Template `reference/lak_template.py` (MF6 6.8.1, flopy 3.11.0), modes vertical, horizontal,
transient, lkt; each passes `scripts/check_lak.py`. `scripts/selftest.py` runs them plus four
planted pitfalls that must FAIL. Build the aquifer with gwf-builder (its pitfalls apply).
Evidence, test setup and sign tables: `details.md`.

**Units:** m and d. `rainfall`, `evaporation` m/d (a RATE × lake area); `runoff`, `inflow`,
`withdrawal` m³/d; `bedleak` = K_bed/b_bed in 1/d; lake `strt` and outlet `invert` are
ELEVATIONS; LKT C in any mass/m³ unit.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "a lake", "lake level responds", "how much does it leak / gain" | `LAK` (stage is an unknown) | P1–P10 |
| "lake level fixed at 9 m", "sea the aquifer cannot change" | `CHD` (or GHB) on the lake cells | no lake balance; a LAK stage fell 0.32 m in 60 dry days |
| "lake as high-K cells" (MODFLOW-2005 habit) | only to reproduce an old model | 8.364 vs LAK 8.377 m but no bed, no lake budget |
| "closed-basin lake", "P, E, runoff" | LAK, no outlet, `rainfall`, `evaporation`, `runoff`, `withdrawal` in PERIOD data | steady: leakage = P − E + runoff (360 = 450 − 90 m³/d) |
| lake on the land surface / model top | `VERTICAL` connections to the layer-1 cells below (vertical mode) | lake bottom = top of those cells |
| lake cut into the aquifer (deep / pit lake) | `idomain = 0` in lake cells; `VERTICAL` below + `HORIZONTAL` sides (horizontal mode) | P1, P2, P4 |
| "bed sediment 1 m thick, K 0.1 m/d" | `bedleak = 0.1` 1/d | P3; never K_bed itself |
| "bathymetry", "stage–area–volume curve" | lake table (`ntables`, `tables=[(0, "lake.tab")]`, `ModflowUtllaktab`) | P6, P18 |
| "lake drains to a stream", "weir" | `noutlets`, `outlets`, `time_conversion=86400`; stream: `mover=True` on LAK and SFR + `ModflowGwfmvr` | P11; tested LAK → MVR → SFR |
| "lake salinity", "tracer in the lake" | GWT + `LKT` (strt in packagedata, rain/runoff/evap C in `lakeperioddata`) | P12, P19 (lkt mode) |
| stage, area, conductance or bed not stated | **ask** | never invent a bedleak |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0 unless mf6io rule; evidence in details.md)

- **P1 Silent. The connection type sets the geometry: VERTICAL under, HORIZONTAL at the sides.** Side cells typed VERTICAL: lateral exchange 40.25 → 0 m³/d (details.md P1).
- **P2 Silent. Set `idomain = 0` in cells the lake occupies.** Kept active: transient exchange 126.2 → 86.9 m³/d (−31 %), no warning (details.md P2).
- **P3 Silent. `bedleak` is K_bed/b_bed (1/d), not K.** bedleak 0.01 vs 0.1: stage 12.252 vs 11.888 m; bedleak 0 disconnects the lake (details.md P3).
- **P4 Silent. HORIZONTAL belev/telev window, `connlen` = edge → centre, `connwidth` = face.** A window cut Qh 40.25 → 4.55 m³/d; connlen 1/50/100 → 327/78/44 (details.md P4).
- **P5 Silent. Lake `strt` is an ELEVATION, not a depth.** strt 1 starts the lake empty: 68 058 vs 120 946 m³ at 60 d; check_lak fails it (details.md P5).
- **P6 Silent. A lake table sets area and volume but not the vertical conductance.** Tested lake emptied in ~30 d vs 10.01 m at 100 d without the table (details.md P6).
- **P7 Silent. rainfall/evaporation are m/d, runoff/withdrawal m³/d; evaporation is a maximum.** rainfall 450 as a volume: stage 43 700 m, 0 % discrepancy (details.md P7).
- **P8 Silent. The lake stage is not in the head file.** Lake cells hold 1e30, or the aquifer head (8.42 under 10.041); read `lak_stage`; a dry lake obs = bottom (details.md P8).
- **P9 Silent. Leakage and storage signs differ by file; perched cap Q = C·(stage − bottom).** LAK `GWF` −89.99 vs obs `lak` +89.99; obs `storage` < 0 while the lake gains; LAK terms close to ~1e-5 (details.md P9).
- **P10 Silent. 6.8.1 `implicit` gave wrong answers with Normal termination.** Perched lake: exchange 0 instead of 90 m³/d, only the LAK table (66.7 %) shows it (details.md P10).
- **P11 Silent. Outlets need `time_conversion=86400`; flopy `lakeout` external = −1.** Without it the weir passed 0.583 instead of 127.8 m³/d; lakeout 0 drains into itself (details.md P11).
- **P12 Silent. LKT is its own model of the lake.** GWT IC never reaches it (lake C 18.5 vs 84.9); lake C is not in the .ucn; unset rain/runoff C = 0 (details.md P12).
- **P13 Silent. OC needs `printrecord=[("BUDGET","ALL")]`.** The LAK table is the only place P10a shows; check 2 needs it (details.md P13).
- **P21 Silent. A model in feet also needs `length_conversion=3.28081` for WEIR/MANNING outlets.** MF6 ignores the DIS LENGTH_UNITS label: with `time_conversion` only, the weir head was 0.106 vs 0.0714 ft (+49 %); audit FAILs the mismatch (details.md P21).
- **P14 Loud. obs `lak` / `conductance` with an integer id need `id2` = iconn.** "ID2 (iconn) is missing"; use a boundname for the lake sum (details.md P14).
- **P15 Loud. Connection data: belev/telev within the cell, connlen > 0, EMBEDDED nlakeconn 1.** "MUST BE >= cell bottom" (details.md P15).
- **P16 Loud. The default lake solver converges linearly.** bedleak 1: 734 outer iterations, NONE > 3000; template `outer_maximum=500` (details.md P16).
- **P17 Loud. `implicit` with CG stops MF6.** "ASYMMETRIC COEFFICIENT MATRIX ... USE BICGSTAB INSTEAD" (details.md P17).
- **P18 Loud. flopy 3.11 `tables` takes `[(ifno, filename)]`.** The docstring's 4-tuple raises MFDataException (details.md P18).
- **P19 Loud. LKT wiring: `flow_package_name`, an SSM package, LAK not in SSM.** "Could not find flow package with name LAK-X" (details.md P19).
- **P20 Loud. MVR provider id out of range.** "Provider ID < 1 or greater than package size" (details.md P20).

## 3. Workflow

1. **Restate** in one block: the aquifer (gwf-builder), lake footprint and bottom, on-top
   (VERTICAL) or cut-in (idomain 0 + HORIZONTAL) (P1, P2), bedleak (P3), strt as an elevation
   (P5), P and E in m/d, runoff/inflow/withdrawal in m³/d (P7), outlets (P11), steady or
   transient, requested output (stage hydrograph, leakage, lake budget, lake C).
2. **Size:** P − E + runoff vs what the bed passes, Q ≈ C_total·(stage − h), C per vertical cell
   = A/(1/bedleak + 0.5·b/K33); aquifer IC below the lake bottom if it may perch (P10).
3. **Copy the template** with the mode that fits (vertical, horizontal, transient, lkt). Keep
   `boundnames`, the stage and budget files, the obs, `printrecord BUDGET ALL`,
   `outer_maximum=500` (P16) and the `PITFALL` comments that apply.
4. **Check:** `python skills_v2/tools/check_all.py WS` (runs check_lak, with `--gwt` when LKT
   exists), plus the options that fit: `--pass "lak:--expect steady|transient"`,
   `--pass "lak:--smin S --smax S"`, `--pass "lak:--cmin C --cmax C"` (LKT), and
   `--pass lak:--allow-dry-lake` only when a dry lake is the expected answer. A FAIL is fixed or
   reported, never dropped.
5. **Read** with `skills_v2/tools/mf6_read.py` (lake numbers 1-based): `lak_stage(ws, lake=1)`
   (dry → nan), `lak_volume(ws, lake=1)`, `lak_exchange(ws, lake=1, into="lake")`
   (+ = aquifer → lake; `into="aquifer"` flips it; `per_connection=True` per cell),
   `budget_term("ws/gwf.lak.bud", "RAINFALL", t0, t1)` for lake terms (+ = into the lake;
   STORAGE + = volume released, so dV = −STORAGE). Lake C: LKT concentration file.
6. **Report:** stage, the lake budget per term with check_lak's cumulative table (P, E, runoff,
   withdrawal, aquifer, dV), which connections gain or lose (P9), model and LAK
   %-discrepancies, lake C and mass balance for LKT, the bed assumptions (P3) and the solver
   (P10, P16).

## 4. Hand-offs

- The aquifer itself, wells, recharge, rivers → gwf-builder; aquifer plumes → gwt-builder.
- Streams → sfr-builder, UZF → uzf-builder, wells → maw-builder: combined with LAK only the
  LAK → MVR → SFR outlet route was tested; say so.
- Lake temperature (LKE, GWE) → out of this skill; heat → gwe-builder for the aquifer.
