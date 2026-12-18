---
name: maw-builder
description: Build, run and check MODFLOW 6 multi-aquifer wells (MAW) in FloPy — water level inside a pumping well (well-bore head, well loss, skin/filter pack), wells screened across several layers or aquifers, cross-flow through idle wells, flowing artesian wells, pumps limited by the water level, constant-head wells. Uses the gwf-builder flow model; hand plain WEL wells back to gwf-builder and well solute (MWT) to gwt-builder.
---

# MAW builder

Template `reference/maw_template.py` (MF6 6.8.1, flopy 3.11.0), modes thiem (also
`--condeqn CUMULATIVE`), multilayer, headlimit, transient; each passes `scripts/check_maw.py`
against Thiem (+ skin) or Theis at r_w. Build the aquifer with gwf-builder (its P1-P16 apply).
Evidence, test setup and sign tables: `details.md`.

**Units:** m and d. K, `hk_skin` m/d; `rate` m³/d (**negative = pumping**); `radius` is the
**radius** in m (a "20 cm well" is 0.1 m); SPECIFIED conductance and `fwcond` m²/d.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "drawdown / water level in the pumping well", one layer | MAW `condeqn="THIEM"`, 1 connection | or WEL + Thiem correction h_cell − \|Q\|/(2πT)·ln(r_eq/r_w), r_eq ≈ 0.20·Δx: 12.0446 vs MAW 12.0443 m (P1) |
| only aquifer heads at r ≥ 5Δx, one layer | plain WEL (gwf-builder) | MAW adds nothing |
| "screened across aquifers 1 and 3", "multi-layer well" | MAW, one connection per screened cell, THIEM | never split Q by T over WEL cells (P5); idle well = conduit (P6) |
| "gravel pack", "skin", "well efficiency" | `CUMULATIVE` + `hk_skin`, `radius_skin` | not `SKIN` (P2) |
| "screen only in the upper 5 m of the layer" | `MEAN` + scrn_top/scrn_bot, or split the layer + THIEM | THIEM ignores the screen (P4) |
| "measured well loss / specific capacity" | `SPECIFIED`, `hk_skin` = conductance (m²/d) | used as given |
| "flowing artesian well", "discharges at elev. 15 m" | `flowing_wells=True` + `("flowing_well", fwelev, fwcond, fwrlen>0)`, rate 0, IMS MODERATE | P9, P18 |
| "pump intake at 1 m", "may go dry", "pump up to Q" | `("rate_scaling", pump_elev, scaling_length)` + NEWTON | report delivered vs requested (P7) |
| "stop pumping below level X" (MNW2 style) | `head_limit` (legacy; no NEWTON) | `shut_off` can stop the well (P7) |
| "well held at water level 12 m" | `("status","constant")` + `("well_head", 12)` | discharge is in CONSTANT (P13) |
| "abandoned well connecting two aquifers" | MAW with rate 0 | P6 |
| tracer through the well, multi-layer well in GWT | MAW + **MWT** (gwt-builder) | SSM alone is wrong (P11) |
| "early-time well test", "slug", "large diameter" | transient MAW, well storage on (default) | P10 |
| radius, screen, rate sign, pack K not stated | **ask** | never invent a skin |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0; evidence in details.md)

- **P1 Silent. The well-bore head is not in `gwf.hds` (that is the cell head at r_eq ≈ 0.2·Δx).** Cell 14.4261 vs bore 12.0443 m: drawdown understated by 30 %; read `maw_head` (details.md P1).
- **P2 Silent. Pick `condeqn` by purpose: THIEM, CUMULATIVE (skin), MEAN (partial screen), SPECIFIED (measured loss).** SKIN drops the Thiem loss: 9.3031 vs CUMULATIVE 6.9213 m (details.md P2).
- **P3 Silent. `radius` is the radius and must be ≪ 0.2·Δx.** r_w 1.9 m in 10 m cells: bore head 14.3874 ≈ cell head; diameter as radius: drawdown −7 % (details.md P3).
- **P4 Silent. THIEM, SKIN, CUMULATIVE ignore scrn_top/scrn_bot; THIEM also ignores the skin.** Half screen still 12.0443; MEAN honours it (h_w 9.12 → 3.82) (details.md P4).
- **P5 Silent. MAW splits Q by conductance × (h_cell − h_w), not by T.** Multilayer mode 44/56 % vs WEL split by T 33/67 % (details.md P5).
- **P6 Silent. An idle MAW (rate 0) is a conduit.** 52.95 m³/d from layer 1 to layer 3; a WEL with q = 0 moves nothing (details.md P6).
- **P7 Silent. rate_scaling, head_limit and shut_off cut the rate with no message.** −600 requested, −350.82 delivered; shut_off gave 0; check 5 / `--allow-reduction` (details.md P7).
- **P8 Silent. A dry connected cell carries nothing; the rest of the screen takes Q.** Q −300: layer 1 0.00, layer 2 300.00 m³/d, Normal termination (details.md P8).
- **P9 Silent. A flowing well needs `flowing_wells=True`.** Without it 0 vs 281.29 m³/d; discharge is FW-RATE, not RATE (details.md P9).
- **P10 Silent. Well strt and bore storage matter in transient runs.** Early bore drawdown −29 % vs Theis at 0.00085 d; use ambient strt and `--tmin 0.02` (details.md P10).
- **P11 Silent. MAW in GWT needs MWT (or at least SSM).** None: 0.00 of 1000 g injected; cross-flow via SSM 0.03 g vs MWT 510.65 g (details.md P11).
- **P12 Silent. flopy MAW obs ids are 0-based and flopy adds 1; `icon` is not the layer.** `(1,)` read well 2 (15.945 vs 11.547 m); use `maw_head`/`maw_flows` (1-based wells) (details.md P12).
- **P13 Silent. Signs differ by file; constant wells book discharge in CONSTANT.** MAW `GWF` + = aquifer → well, GWF-budget MAW −; RATE 0.0 / CONSTANT −500.0 (details.md P13).
- **P20 Silent. The well cell must be square among equal neighbours.** THIEM / SKIN / CUMULATIVE take r_eq = 0.14 sqrt(dx^2 + dy^2) (Peaceman), derived for that geometry: a 12 x 2 m well cell gave +5.6 % discharge in step 2b EPK05 (details.md P20).
- **P14 Loud. Over-pumping without rate reduction fails to converge.** −600 m³/d: only rate_scaling + NEWTON or head_limit without NEWTON ran (details.md P14).
- **P15 Loud. r_w ≥ r_eq or SKIN with hk_skin ≥ K stops MF6.** "Invalid calculated negative conductance" blames the skin even for THIEM (details.md P15).
- **P16 Loud. strt or constant well_head below the typed well bottom stops MF6.** Checked before the bottom is reset to the cell bottom (details.md P16).
- **P17 Loud. Connection count and duplicate cells.** ngwfnodes too small, or two connections to one cell without MEAN (details.md P17).
- **P18 Loud. Flowing wells with fwrlen = 0 crash with no ERROR REPORT.** "floating divide by zero" on stdout; fwrlen 1 m + IMS MODERATE works (details.md P18).
- **P19 Loud. Obs id off by one with a single well.** "specified value is 2" (P12) (details.md P19).

## 3. Workflow

1. **Restate** in one block: radius (not diameter), screened cells or elevations per well,
   condeqn and why (P2, P4), rate with sign (P13), pump elevation / head limit (P7), flowing
   elevation (P9), steady or transient, m and d; plus the gwf-builder aquifer block.
2. **Size:** Δx ≥ 5·r_w, better 20·r_w (P3); s_w ≈ |Q|/(2πT)·ln(R/r_w) (+ skin); if it reaches
   the screen bottom use rate_scaling + NEWTON (P7, P14).
3. **Copy the template** with the mode that fits (thiem, thiem `--condeqn CUMULATIVE`,
   multilayer, headlimit, transient). Keep `head_filerecord`, `budget_filerecord`,
   `mfrcsv_filerecord`, `save_flows`, OC printrecord and the `PITFALL` comments that apply.
4. **Check:** `python skills_v2/tools/check_all.py WS` (runs check_maw + check_gwf), plus the
   analytical options that fit: `--pass "maw:--thiem T R1 [--skin HK_SKIN R_SKIN K]"` (single
   confined layer, steady), `--pass "maw:--theis T S H0 --tmin 0.02"` (transient), and
   `--pass maw:--allow-reduction` only when a reduced rate is intended. A FAIL is fixed or reported.
5. **Read** with `skills_v2/tools/mf6_read.py`: `maw_head(ws, well=1)` (bore head, well 1-based),
   `maw_flows(ws, well=1)` (`q_conn` per connection + `node`, `rate`, `fw_rate`, `constant`,
   `storage`, `total_rate`), `pumped_concentration(ws, package="MAW-1")` with MWT, and
   `value_at` / `drawdown_at` for aquifer heads (cell head at the well, P1).
   Signs: `q_conn` + = aquifer → well; `rate`/`fw_rate`/`constant`/`total_rate` < 0 = water out of
   the well; `budget_term(gwf.cbc, "MAW")` has the opposite (aquifer) sign.
6. **Report:** bore head and drawdown, delivered vs requested rate ("delivered 350.8 of 600
   m³/d"), per-layer inflow (m³/d and %), cross-flow (negative `q_conn`), dry connections, the
   budget discrepancy and the check results.

## 4. Hand-offs

- Aquifer setup, plain WEL wells, heads/drawdown away from the well → gwf-builder.
- Concentration in the well, tracer injection, contaminated inflow to a supply well →
  gwt-builder + MWT (P11; MWT is outside the verified gwt template: state it).
- Heat in wells (MWE) → gwe-builder, outside the verified templates.
- Capture zones of a MAW well → prt-builder; MAW is in the flow budget the particles use.
- Slanted / horizontal wells, MVR routing, DISV grids: not tested here; say so.
