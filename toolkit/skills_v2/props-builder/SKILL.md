---
name: props-builder
description: Build, run and check MODFLOW 6 time-varying hydraulic properties and array/grid input in FloPy — TVK (K that changes over time: clogging, colmation, dewatering, grouting, excavation), TVS (storage that changes: aquifer-compaction approximations), RCHA/EVTA (recharge and ET as arrays on large grids, irch/ievt, surface/rate/extinction depth), the grid-based CHDG, WELG, RIVG, GHBG, DRNG (boundaries from rasters, 3.0e30 = no boundary), and OBS used systematically (head, drawdown, flow-ja-face, package-flow observations vs the binary output). Load with gwf-builder.
---

# Props builder

Template `reference/props_template.py` (MF6 6.8.1, flopy 3.11.0), modes tvk, tvs, arrays, grid, obs;
each builds its twin(s) in `WS/twin_*` (same model written another way: they agree to ≤ 4.5e-10 m)
and passes `scripts/check_props.py`; `scripts/selftest.py` runs them, the OBS-vs-reader comparison,
one demo and eight planted pitfalls that must FAIL (~60 s). Readers: `tools_props.py`. DIS grids only.

**Units:** m and d. TVK k in m/d; TVS ss in 1/m, sy (-); recharge and ET rates in m/d; EVT surface is
an ELEVATION (m), depth an extinction DEPTH (m, > 0). flopy cellids, irch, ievt are 0-BASED.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "K drops from day 100" (clogging, colmation, grouting), "excavation raises K" | NPF + `ModflowUtltvk` block in the period the change starts: k, k22, k33 | tvk mode; P1, P2 |
| "Ss / Sy changes", "compaction reduces storage" (approximation) | STO with a PERIOD block in that period + `ModflowUtltvs`, DISABLE_STORAGE_CHANGE_INTEGRATION | tvs mode; P3–P5; real compaction → csub-builder |
| gradual change within a period | TVK/TVS with a TS6 time series | not tested here: say so |
| recharge map / zones on a large grid | `ModflowGwfrcha(recharge=(nrow, ncol), irch=highest active layer, 0-based)` | arrays mode; P6–P9, P14 |
| ET with extinction depth | `ModflowGwfevta(surface=ELEVATION, rate, depth)` (linear) | P9, P10; ET curve → list EVT `nseg` |
| fixed heads, rivers, GHB, drains or wells from a raster covering much of the grid | CHDG / RIVG / GHBG / DRNG / WELG arrays, 3.0e30 elsewhere | grid mode; P11, P12, P24 |
| a few boundary cells | list CHD/RIV/GHB/DRN/WEL (gwf-builder) | P19: smaller files, same answer |
| observation well, hydrograph | OBS `head` (cell value) or `value_at` for a point | obs mode; P15, P16 |
| "drawdown since pumping began" | strt = pre-pumping heads, or `drawdown_at` | P17 |
| flow across a face, leakage time series | OBS `flow-ja-face`, package obs (riv, chd, ...) | P18 |
| obs to compare with field data | csv at full precision (no DIGITS), one row per step | P13, P20 |

## 2. Pitfalls (MF6 6.8.1 / flopy 3.11.0; evidence in details.md)

- **P1 Silent. TVK values persist, also through an empty block; only listed cells change.** Period 3 = the zone twin (2.3e-10 m), 0.718 m off the base; relist the original K to end it (details.md P1).
- **P2 Silent. TVK `k` changes K only; k33 and a GIVEN k22 keep their start values (also defaulted k33 or K33OVERK ratios); an omitted k22 follows k.** k only vs all three lowered: 0.287–0.523 m; list k, k22, k33 (details.md P2).
- **P3 Silent. TVS acts only in periods where STO has its own PERIOD block.** STO `{0: True}` only: ss stayed 1.0e-3 (not 2e-4), 0 TVS lines, head 16.977 vs 16.829 m (details.md P3).
- **P4 Silent. TVS storage-change integration (default) conserves Ss·V·h from elevation 0: heads jump.** ss ÷5: 17.09 → 82.89 m (424.7 m if shifted 100 m); discrepancy 0.0; use DISABLE_STORAGE_CHANGE_INTEGRATION (details.md P4).
- **P5 Silent. Water-table cells store by sy, steady periods not at all.** ss 1e-3 → 1e-5 moved heads 0.0022 m vs sy 0.2 → 0.1 0.0439 m; all-steady TVS: 0.0 m (details.md P5).
- **P6 Silent. RCHA on inactive top cells (idomain 0/−1) is dropped, FIXED_CELL or not.** 480 of 980 m³/d applied; irch → layer 2: 980; list RCH stops instead (P23) (details.md P6).
- **P7 Silent. Dry top cells pass recharge down unless FIXED_CELL.** All 150 layer-1 cells dry: 980 of 980 m³/d to layer 2; FIXED_CELL: 0 of 980 (details.md P7).
- **P8 Silent. flopy `irch` / `ievt` are 0-based (written +1).** irch=1 put recharge on layer 2 (nodes 151–300) (details.md P8).
- **P9 Silent. flopy defaults: RCHA recharge 0.001; EVTA surface 0, rate 0.001, depth 1.** Omitted ET arrays: max ET everywhere, −3.900 vs −2.261 m³/d (+73 %) (details.md P9).
- **P10 Silent. EVTA surface is an ELEVATION, depth > 0, linear only.** Surface typed as a depth: −3.900 vs −2.261; depth −2 runs (−1.700); NSEG 3 list EVT −2.025 (details.md P10).
- **P11 Silent. Grid packages: only 3.0e30 means "no boundary".** Fill 0 → all 480 cells CHD (heads 0–16 m); −999, 1e30 likewise (details.md P11).
- **P12 Silent. In grid packages the first array (head/q/stage/bhead/elev) decides; 3.0e30 left in the others is a value.** cond 3.0e30: head pinned, discrepancy 200 %; stage 3.0e30: cell dropped; stage empty everywhere: stage 0, −637.7 m³/d (details.md P12).
- **P13 Silent. OBS writes every time step, whatever OC saves.** OC LAST: 9 obs rows vs 2 head records; compare at common times (details.md P13).
- **P14 Silent. Recharge / ET on CHD cells is booked as 0.** 40 of 1020 m³/d missing from the RCHA budget (details.md P14).
- **P15 Silent. OBS cellids: flopy 0-based, file 1-based.** 1-based typed in flopy read layer 2: 12.613 vs 12.886 m; 1-layer model stops (P27) (details.md P15).
- **P16 Silent. OBS `head` is the cell head.** = head file (3.6e-15); 5 m off the centre `value_at` differs by 0.178 m (details.md P16).
- **P17 Silent. OBS `drawdown` = strt − h, not relative to an earlier period.** 0.480 m before pumping; 2.540 vs 2.060 m pumping-only (+23 %) (details.md P17).
- **P18 Silent. flow-ja-face(ID, ID2) > 0 = into ID; package obs > 0 = into the aquifer.** West→east: q(5,6) = −16.46; wel −300, riv +18.71 (details.md P18).
- **P19 Silent. Grid input writes every cell: it pays only for dense boundaries.** Same heads (0.0); 1 % DRN of 90 000 cells: 2.9 MB vs 0.04 MB list; 100 %: 3.1 vs 3.7 MB (details.md P19).
- **P20 Silent. OBS DIGITS truncates (default ~16 digits, not 6).** DIGITS 4: head error 0.0048 m, flow 0.0048 m³/d (details.md P20).
- **P21 Silent. OBS on a cell without that boundary writes 3.0e30, no error.** riv obs off the river: 3.0e30 every row; well absent in period 1: that row (details.md P21).
- **P22 Loud. TVK K ≤ 0.** "TVK changed hydraulic property K is <= 0 for cell (1,1,9)" (details.md P22).
- **P23 Loud. List RCH on an idomain ≤ 0 cell.** "Cell is outside active grid domain: (1,10,1)" (details.md P23).
- **P24 Loud. Grid MAXBOUND below the boundary count.** MAXBOUND 10 for 48 cells: "Cell is already a constant head ((1,1,1))"; omit it (details.md P24).
- **P25 Loud. RCHA/EVTA budget terms are "RCHA"/"EVTA".** `budget_term(cbc, "RCH")`: KeyError "no 'RCH' record"; grid packages keep CHD, RIV, ... (details.md P25).
- **P26 Loud. NaN in a grid array; RIVG rbot left at 3.0e30.** "forrtl: error (65): floating invalid"; "RIVER STAGE (14.0000) IS LESS THAN RIVER BOTTOM" (details.md P26).
- **P27 Loud. OBS 1-based cellid in a 1-layer model.** "Layer number in list (2) is outside of the grid" (details.md P27).

## 3. Workflow

1. **Restate** in one block: the aquifer (gwf-builder); each property change as `period: cells, k/k22/k33
   or ss/sy old → new` (P1, P2, P5) with STO period blocks (P3) and the integration choice (P4); each
   array/grid package with its layer (irch/ievt 0-based, P6–P8), units (P10) and no-data value (P11);
   each observation with its 0-based cellid and type (P15–P18). m and d.
2. **Copy the template** with the mode that fits (tvk, tvs, arrays, grid, obs). Pass every array
   (P9), keep `saverecord` HEAD/BUDGET ALL (needed by the checks) and the `PITFALL` comments. Build a
   twin when you can (restart, list version, steady run): the template shows how.
3. **Check:** `python skills_v2/tools/check_all.py WS` (runs check_gwf and check_props; direct call
   `python skills_v2/props-builder/scripts/check_props.py WS [--gwf gwf] [--allow-dense]
   [--allow-integration] [--rtol 1e-6]`). It recomputes the flows with NPF + TVK (persisting), STO-SS
   with the intended ss, the recharge balance, every cell's ET, the grid no-data rules, and every OBS
   value against the head and budget files. A FAIL is a finding to fix or report.
4. **Read** with `skills_v2/tools/mf6_read.py`: `read_obs(csv, column)` (names upper-case),
   `value_at` / `series_at` (points), `drawdown_at`, `budget_term(cbc, "RCHA"|"EVTA"|"CHD"|"RIV"|...,
   package=, node=)` (P25); and `tools_props.py`: `props_in_effect(ws, kper)` (K, k22, k33, ss, sy MF6
   uses), `grid_cells(ws, "RIV-1", kper)`, `obs_vs_output(ws)` (every obs vs the binary output).
5. **Report:** heads/flows per period before and after each property change (twin values), the
   recharge applied vs specified, ET total, boundary flows by package, obs series with sign and units,
   and which pitfalls were ruled out (P3, P4, P6, P11, P21).

## 4. Hand-offs

- Aquifer, list boundaries, wells → gwf-builder; real aquifer compaction → csub-builder; delayed
  recharge through the vadose zone → uzf-builder; well-bore heads → maw-builder; DISV/DISU grids →
  disv-/disu-builder (check_props reads DIS only).
- Not tested here: TS/TAS time series in TVK/TVS/RCHA, ATS, mover on grid packages, boundnames,
  binary OBS output, TVK with XT3D or rotated K; say so.
