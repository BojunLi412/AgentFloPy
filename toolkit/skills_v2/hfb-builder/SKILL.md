---
name: hfb-builder
description: Build, run and check MODFLOW 6 horizontal flow barriers (HFB) in FloPy — faults, slurry walls, sheet piles, cutoff walls that penetrate only some layers, grout curtains, thin low-permeability barriers on DIS or DISV grids, flow around the end of a wall, head drop across a wall. Uses the gwf-builder flow model; thick clay layers (vertical resistance) stay in gwf-builder as low K33.
---

# HFB builder

Template `reference/hfb_template.py` (MF6 6.8.1, flopy 3.11.0), modes series, partial,
multilayer, disv (+ low-K references partial-lowk, multilayer-lowk); each passes
`scripts/check_hfb.py` against the series resistance or a fine low-K twin. Build the aquifer
with gwf-builder (its P1-P16 apply). Evidence and test setup: `details.md`.
Readers and placement helpers: `tools_hfb.py` (tests: `test_tools_hfb.py`, `test_staircase.py`).

**Units:** m and d. `hydchr` = K_wall / b_wall in **1/d** (K in m/d, b in m); < 0 = multiplier;
0 = impermeable. HFB has no budget term: its flow is in FLOW-JA-FACE.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "slurry wall K 1e-8 m/s, 0.6 m thick" | HFB, hydchr = 1e-8·86400/0.6 = 1.44e-3 1/d | `hydchr_of(K, b, "m/s")` (P2, P3) |
| "sheet pile", "impermeable wall" | HFB hydchr = 0 (or K_joint/b if leakage known) | Q 0 exactly |
| "fault reduces transmissivity 10×" (no K, b) | HFB hydchr **< 0** = multiplier (−0.1) | P1; state it is a calibration factor |
| wall along rows/columns | one pair per face, cellid1/2 = the two cells | never list a face twice (P4) |
| diagonal / curved / closed fault on DIS | `barriers_along_line(grb, xy, hydchr, layers)` → HFB rows, per-face hydchr | P5; several faults in one call |
| fault on an unstructured grid | DISV mesh with the line as a constraint, pairs on edges, **XT3D off** | P9, disv mode |
| "cutoff wall to 20 m depth", partial penetration | HFB on the layers above that depth only | flow passes under (P8) |
| "wall around a site", open end, funnel | partial wall, report flow around the end | partial mode |
| "liner", "geomembrane" (horizontal sheet) | vertical HFB pairs (k,i,j)-(k+1,i,j), area = cell plan area | P6; clay layer = low K33 instead |
| wall in an unconfined aquifer | HFB + icelltype 1; Picard (mean sat. thickness) | Newton +20.6 % (P7) |
| wall as low-K cells | only if the cells are as thin as the wall, or K_eq | P10 |
| K_wall, thickness, depth, or wall position not stated | **ask** | never invent a hydchr |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0; evidence in details.md)

- **P1 Silent. A negative hydchr is a conductance multiplier, not a wall.** −0.1: Q 9.1743 of 10.000 m³/d; −1.5: 10.0334, more than no wall (details.md P1).
- **P2 Silent. hydchr is K_wall / b_wall (1/d), not K_wall.** K passed for a 0.5 m wall: Q 0.9091 vs 1.6667 m³/d (−45.5 %); only `--series` catches it (details.md P2).
- **P3 Silent. Convert K to per day; b and K in the same length.** m/s unconverted: Q 2.3e-5 (86400× too tight); b in cm: −98.8 %; ft/ft = m/m (details.md P3).
- **P4 Silent. A face listed twice is two walls in series; cellid order does not matter.** Duplicate: Q 0.9091 vs 1.6667; swapped order 1.6667 (details.md P4).
- **P5 Silent. A diagonal or curved wall is a staircase: both faces of every step, each with hydchr × |n_trace·n_face|.** x-faces only 5389 vs 9.77 m³/d; one hydchr on every face leaks (|cos a|+|sin a|)× (+9.5 % at 10°, +23 % at 45°, any dx); per-face: straight exact, well ≤ 0.56 %, quarter circle +0.1 %; old uniform `staircase_factor` −8.5 % on it (details.md P5).
- **P6 Silent. Vertically adjacent pairs are accepted and block vertical flow.** Column Q 66.667 → 8.6957 (hydchr × plan area); horizontal barriers leave vertical flow alone (details.md P6).
- **P7 Silent. Unconfined: the wall scales with saturated thickness (mean; upstream with NEWTON).** Picard 2.4997 = Dupuit 2.5000; Newton 3.0142 (+20.6 %); as confined 3.3333 (details.md P7).
- **P8 Silent. A partially penetrating wall is bypassed underneath.** Layers 1-2 of 3: Q 29.107 vs 30.303 without (−3.9 %), fully penetrating 5.008 (details.md P8).
- **P9 Silent. XT3D + HFB on skewed faces is wrong.** Triangles: wall flux +4.64 %, head error 1.07 m vs +0.27 % / 0.023 m with XT3D off; DIS exact (details.md P9).
- **P10 Silent. A low-K cell is a wall only if it is as thin as the wall.** K_wall in a 10 m cell: Q 0.0990 vs 1.6667 (17×); K_eq 0.019962 → 1.66681; 0.5 m column within 0.06 % of HFB (details.md P10).
- **P11 Silent. A barrier touching an inactive cell is dropped with only a WARNING.** "HFB connection between inactive cell(s) will be excluded", Normal termination; flopy stops only if idomain was set first (details.md P11).
- **P12 Silent. flopy period keys are 0-based; an empty list removes all barriers.** `{1: bars}`: no wall in period 1 (Q 10.000); `{0: bars, 1: []}`: wall gone in period 2 (details.md P12).
- **P13 Silent. HFB has no budget term.** cbc holds only FLOW-JA-FACE, DATA-SPDIS, CHD; read the wall flow with `hfb_flows` (details.md P13).
- **P14 Loud. Pairs that do not share a face stop MF6.** "HFB no. 1 is between two unconnected cells: (1,1,51) and (1,1,53)" (1-based) (details.md P14).

## 3. Workflow

1. **Restate** in one block: wall position and length, layers it cuts (P8), K_wall and b_wall →
   hydchr in 1/d (P2, P3) or a multiplier (P1), confined/unconfined and Newton (P7), grid (DIS or
   DISV, XT3D off at barriers: P9), plus the gwf-builder aquifer block.
2. **Place the barriers:** one pair per face (P4); traces → `rows = barriers_along_line(grb, xy,
   hydchr, layers)` (per-face hydchr; curves, closed outlines, several faults; P5); DISV → mesh
   with the line as a constraint (disv mode). Stress period data `{0: rows}` (P12).
3. **Copy the template** with the mode that fits (series, partial, multilayer, disv). Keep OC
   `budget_filerecord` + `saverecord BUDGET ALL` (P13), `printrecord BUDGET` and the `PITFALL` comments.
4. **Check:** `python skills_v2/tools/check_all.py WS` (runs check_hfb + check_gwf/check_disv),
   plus what fits: `--pass "hfb:--series HL HR L K HYDCHR"` (1D full-width wall) or
   `--pass "hfb:--ref REFWS"` (a copy with the wall as thin low-K cells, P10). check_disv's
   "XT3D off" WARN on a barrier mesh is expected (P9); a staircase WARN means unweighted hydchr (P5).
   A FAIL is fixed or reported.
5. **Read** with `skills_v2/tools/mf6_read.py` (or `tools_hfb.py`, which re-exports it): `hfb_flows(ws)` (per barrier: `q` + = cellid1 → cellid2, `dh`,
   `wall_drop`, applied `hydchr_eff`), `read_hfb(ws, kper)`; heads with
   `skills_v2/tools/mf6_read.py` `value_at` (DIS/DISV) and boundary flows with `budget_term`
   ("CHD", "GHB", ...; + = into the model). No `budget_term(..., "HFB")` exists (P13).
6. **Report:** flow with and without the wall (run both), flow through vs around/under the wall
   (m³/d and %), head drop across it, hydchr and its derivation, the check results.

## 4. Hand-offs

- Aquifer, boundaries, wells, recharge → gwf-builder; unstructured grids → disv-builder (keep
  XT3D off at barrier faces, P9).
- Plume held back by a wall, funnel-and-gate → gwt-builder on this flow field (HFB acts on the
  GWF conductance; GWT dispersion across the wall is not reduced: untested, say so).
- Capture zones and travel times around a wall → prt-builder.
- Thick aquitards, clay lenses → gwf-builder low K33 / low K cells, not HFB.
- DISU grids, HFB in multi-model exchanges: not tested here; say so.
