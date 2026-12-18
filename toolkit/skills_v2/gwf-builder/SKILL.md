---
name: gwf-builder
description: Build, run and check MODFLOW 6 groundwater flow (GWF) models in FloPy — confined or unconfined aquifers, regional throughflow, pumping wells and drawdown, recharge, rivers/drains/general-head boundaries, steady or transient (storage) runs. Also the flow half of any transport, heat or particle model. Hand off solute transport to gwt-builder, heat to gwe-builder, pathlines/capture zones to prt-builder.
---

# GWF builder

Start from `reference/gwf_template.py` (MF6 6.8.1, flopy 3.11): six modes, each passing
`scripts/check_gwf.py` against an analytical solution. Units: m and DAYS; K in m/d
(m/s × 86400), Q in m³/d, recharge in m/d (mm/yr ÷ 365000), Ss in 1/m, conductance
C = K_bed·L·W/M_bed in m²/d. Evidence for every pitfall: `details.md`.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "confined", "between two lakes/rivers at fixed level" | `CHD` at both ends, NPF `icelltype=0` | linear head between CHD cell centres |
| "unconfined", "water table", "phreatic", "sand aquifer at surface" | NPF `icelltype=1`; transient: STO `iconvert=1`, `sy` | P1, P2; `top` must be above the water table |
| "recharge 300 mm/yr", zones of recharge | `ModflowGwfrcha(recharge=array)` in m/d | one value per cell (P10) |
| "river, stage 9 m, bed K / thickness" | `RIV` (stage, cond, rbot) | leakage capped when head < rbot (P9) |
| "sea/lake/distant boundary with a resistance" | `GHB` (bhead, cond) | no cap; use CHD only if the head is truly fixed |
| "drain", "ditch", "seepage face" | `DRN` (elev, cond) | removes water only |
| "well pumping 500 m³/d" | `WEL` with **q = −500** | P6; drawdown per P7; unconfined: P8 |
| "after 10 days", "drawdown vs time", "storage" | STO with `transient={0: True}` written explicitly | P3 |
| "steady state", "long-term" | no STO (or `steady_state={0: True}`) | say so in the restatement |
| "top/bottom boundary", "north/south side" | **ask** unless the meaning is certain | map edge = row; aquifer top/base = layer (P5) |
| K, thickness, conductance or Q not stated | **ask** | never invent a conductance |
| "anisotropy rotated", "fracture strike N20E", K11/K22 with an angle | NPF `angle1` (counter-clockwise from +x: 90 - azimuth) **and** `xt3doptions=True` | without XT3D the rotation is dropped (P20); audit FAILs it |
| a stress that stops ("no recharge after the spin-up", "pumping for 30 d, then recovery") | an explicit (empty) PERIOD block where it stops | list input persists into every later period (P21) |

## 2. Pitfalls

Tested on MF6 6.6.2 and re-verified on MF6 6.8.1 / flopy 3.11.0 unless marked mf6io rule.

- **P1 Silent. "Unconfined" needs NPF `icelltype=1`.** With 0, T ignores the head: midpoint 7.500 vs Dupuit 7.906 m, with recharge 8.125 vs 9.354 m (details.md P1).
- **P2 Silent. Transient unconfined also needs STO `iconvert=1` and an explicit `sy`.** Old settings gave s(50 m) = 1.352 vs 0.058 m, 23 × too large; omitted `sy` becomes 0.15 (details.md P2).
- **P3 Silent. Only STO decides steady vs transient; write `transient={0: True}`.** No STO ran steady: s = 3.784 vs 0.858 m transient; pass `--expect` (details.md P3).
- **P4 Silent. TDIS `time_units` is only a label (mf6io rule).** HOURS with K in m/d simulated 24 d: s = 3.759 vs 2.704 m (+39 %), Theis still passes; `--time-units UNIT` catches it (any consistent unit set is valid; details.md P4).
- **P5 Silent. Map side names to rows/columns, not to a layer.** "Top" as layer 0 put CHD on every cell: drawdown 0.000 vs 6.348 m (details.md P5).
- **P6 Silent. WEL q < 0 pumps, q > 0 injects (mf6io rule).** q = +500 made a +6.348 m mound (details.md P6).
- **P7 Silent. The well-cell head is not the well-bore head.** It is the Thiem head at r_eq = 1.99 m (0.20·Δx); cell s 6.348 vs bore 8.729 m; compare Thiem at r ≥ 5Δx (0.40 % vs 2.5 % at 2Δx) (details.md P7).
- **P8 Silent. An unconfined well asking for more than the aquifer gives dries its cell.** q = −600 → HDRY, WEL delivered 0 m³/d, Normal termination; Newton + `auto_flow_reduce=0.1` delivered −421.5: report the shortfall (details.md P8).
- **P9 Silent. RIV caps leakage at C·(stage − rbot) once head < rbot (mf6io rule).** Inflow 0.100 vs 0.636 m³/d with GHB; rbot below the cell bottom is not rejected (details.md P9).
- **P10 Silent. Zoned recharge must be an array.** Collapsing zones with max() doubled recharge (1.010 vs 0.551 m³/d), peak head 15.036 → 15.200 m (details.md P10).
- **P11 Silent. Omitted arrays are not errors: flopy writes defaults (k, strt 1.0, sy 0.15, ss 1e-5).** Default `strt=1.0` below botm → 19 of 21 cells HDRY; pass every array (details.md P11).
- **P12 Silent. Set OC `printrecord=[("BUDGET","ALL")]`.** Otherwise one budget per period (1 table vs 10), so earlier steps go unchecked (details.md P12).
- **P17 Silent. A storativity S is not SS: SS = S/b (or `storagecoefficient=True`).** S = 3e-4 typed as SS in 25 m: Theis drawdown 0.977 vs 2.040 m at 1 d; bench3 ESP04, ESP06; audit WARNs SS·b > 5e-3 (details.md P17).
- **P18 Silent. With STO, MF6 runs TRANSIENT unless STEADY-STATE says otherwise; `transient={0: False}` is not steady.** It writes an empty PERIOD block: 0.0096 vs 0.925 m steady; use `steady_state={0: True}`; 9 haiku runs; audit FAILs (details.md P18).
- **P19 Silent. Never override a setting the request fixes; report the alternative as a sensitivity.** HSP06: stated-confined layers made convertible + Newton/AFR gave 0.048 vs 0.247 m; AFR only when the rate is not prescribed (details.md P19).
- **P20 Silent. Rotated anisotropy needs NPF XT3D.** ANGLE1 with K22 != K and the standard formulation drops the cross terms of the rotated tensor, with no message: step 2b MFL05 drawdowns +7 % / +34 % (details.md P20).
- **P21 Silent. List input persists into later periods.** RCH / EVT / WEL rows given only for a steady period 1 stay on in every later period until a new PERIOD block: step 2b HSP03 v25: 45 vs 54 shut-downs (details.md P21).
- **P13 Loud. Tighten `inner_dvclose` with `outer_dvclose`.** Only `outer_dvclose=1e-6` failed at step 23 of 40; `inner_dvclose=1e-8` converged (details.md P13).
- **P14 Loud. botm ≥ top or K ≤ 0 stops MF6.** "THICKNESS <= 0" / "Hydraulic property K is <= 0" (details.md P14).
- **P15 Loud. Cellids are 0-based in FloPy, 1-based in MF6 messages.** Col 101 of 101 → "cellid (1,1,102) ... is invalid" (details.md P15).
- **P16 Loud. RIV stage < rbot stops MF6.** "RIVER STAGE (5.0000) IS LESS THAN RIVER BOTTOM (6.0000)" (details.md P16).

Always call `run_simulation(silent=True, report=True)` and show the buffer tail on failure.

## 3. Workflow

1. **Restate** in one block: grid and layers, K and thickness, confined/unconfined (P1,
   P2), each boundary with its cells (P5), wells with sign (P6), recharge in m/d, steady
   or transient (P3) and duration, all in m and d (P4).
2. **Size it:** edges beyond 1.5·√(T·t/S) from wells, refine near wells, pre-check
   unconfined drawdown (P8), `strt` above the cell bottoms (P11) (details.md Notes).
3. **Copy the template** with the mode that fits: `confined`, `recharge`, `ghb`,
   `unconfined`, `well` (steady Thiem) or `theis` (transient well). Keep the
   `PITFALL` comments that still apply.
4. **Check:** `python skills_v2/tools/check_all.py WS`, then the analytical options that fit
   (`--pass "gwf:ARGS"`; examples with template values in details.md Notes):
   `--expect steady|transient` (always), `--time-units UNIT` (the unit you converted to), `--hmin H --hmax H`,
   `--profile linear|dupuit --hl HL --hr HR [--rch R --k K --b B | --base Z]`,
   `--ghb BHEAD COND HR K B`, `--thiem Q T R1 R2 ...` (R1 ≥ 5Δx, P7),
   `--theis Q T S H0 R1 ... --tmin T`, `--allow-dry` only if whole columns are meant to dry (dry cells above the water table are [INFO]).
   A FAIL is a finding to report or fix; never drop it. No analytical twin: run the
   base checks and a simplified twin. Before answering: `python skills_v2/tools/finish_gate.py WS --keys ...`.
5. **Read results** with `skills_v2/tools/mf6_read.py`: `value_at` / `series_at` (heads at
   x, y; y from the south edge), `drawdown_at` (+ = head fell), `time_to_reach`,
   `budget_term(lst, "WEL"|"RCH"|"CHD"|...)` for boundary flows (+ = into the model).
6. **Report:** heads and drawdowns at the requested points, the budget by package
   (recharge in, boundary out, well), %-discrepancy, dry cells, any WEL shortfall (P8).

## 4. Hand-offs

- Solute transport → gwt-builder; heat → gwe-builder; particles, capture zones →
  prt-builder (all reuse this flow model: keep `save_specific_discharge=True`).
- Well-bore head, multi-layer screens → maw-builder; routed streams → sfr-builder;
  lakes → lak-builder; unsaturated zone → uzf-builder; density → buy-builder;
  unstructured grids → disv-builder. Subsidence (CSUB) has no tested skill: say so.
