---
name: csub-builder
description: Build, run and check MODFLOW 6 CSUB (skeletal storage, compaction, land subsidence) in FloPy — aquifer-system compaction under pumping, clay interbeds with or without delay (Terzaghi consolidation), preconsolidation stress, elastic vs inelastic storage, compression indices, geostatic stress, z-displacement / land subsidence. Uses the gwf-builder flow model; replaces STO ss.
---

# CSUB builder

Template `reference/csub_template.py` (MF6 6.8.1, flopy 3.11.0), modes coarse, nodelay, delay, subsidence;
each passes `scripts/check_csub.py` (stress path 0.23–1.3 %, Terzaghi RMSE(U) 0.0064, Theis 0.18 %).
Build the aquifer with gwf-builder (its P1–P16 apply). Evidence and setups: `details.md`.
**Units:** m, DAYS; Ss 1/m, Cc/Cr dimensionless, kv m/d, pcs0/sig0/stresses in m of water; compaction + = down.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "subsidence from pumping", "skeletal specific storage Ss" | CSUB `cg_ske_cr` (+ `cg_theta`), STO `ss=0` | P5, P6, P19 |
| "clay lenses / interbeds compact instantly" | no-delay interbeds: `ssv` (inelastic) then `sse` | P4, P8 |
| "thick clay, consolidation takes years", "residual compaction" | `delay` interbeds: one-bed `thick`, `rnb` beds, `kv` | P9, P11 |
| "constant Ss", compare with MODFLOW-2005 SUB | `head_based=True` (pcs0 < 0 = overconsolidated) | P1, P2 |
| "stress-dependent", "effective stress", real depth | default formulation + overburden as `sig0` | P2, P14 |
| "compression index Cc, Cr, void ratio" | `compression_indices=True`, e0 = θ/(1−θ) | P3 |
| "preconsolidation stress / head", "overconsolidated by X m" | `pcs0` offset (+X; HEAD_BASED −X) or SPECIFIED_* absolute | P1 |
| "land subsidence at point P", "subsidence map" | `zdisplacement_filerecord`, layer 1 | P17 |
| "recovery / rebound" | recovery period: elastic part returns, inelastic stays | P2 |
| water table falls through compressible sediments | ask; results in water-table cells are unreliable | P12 |
| Ss, Cc, clay thickness, pcs, kv, or overburden not stated | **ask**; never reuse the flopy defaults | P7 |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0; evidence in details.md)

- **P1 Silent. pcs0 is an OFFSET from the initial effective stress; under HEAD_BASED its sign flips.** Absolute 17 typed as offset → elastic only 4.31e-5 vs 4.31e-3 m; HEAD_BASED +2: +66 % (any + = 0, check FAILs); absolute < σ'0 raised silently (details.md P1).
- **P2 Silent. Without HEAD_BASED, Ss scales as σ'0/σ' (centre, end of step).** σ' 15→20 m: −14 % vs Ss·b·Δh, one step −25 %; deep (sig0 200) −1.2 %; recovery leaves −1.3 % (details.md P2).
- **P3 Silent. COMPRESSION_INDICES makes ssv/sse/cg_ske_cr dimensionless Cc/Cr.** Ss typed: 2400× too little; Cc typed as Ss: 14.65 m in 50 m (56×); + HEAD_BASED: 28×, no error (details.md P3).
- **P4 Silent. packagedata order is ssv (inelastic) before sse (elastic).** Swapped: 5.0e-5 instead of 5.0e-3 m, 100× too little, no check (details.md P4).
- **P5 Silent. CSUB stores water compressibility θβγw (CSUB-WATERCOMP); it is not compaction.** θ 0.3: +14 % of Ske 1e-5; Theis S = (Ske+θβγw)b: NRMSE 0.18 % vs 1.00 % without (details.md P5).
- **P6 Silent. cg_ske_cr applies to every cell; coarse thickness = cell − interbeds (thick×rnb for delay).** 50 m cell, 10 m bed: coarse 2.0e-3 = Ske·40·Δh (details.md P6).
- **P7 Silent. Omitted cg_ske_cr/cg_theta become 1e-5 and 0.2 (flopy defaults).** Unasked 1.875e-3 m; under indices Cr 1e-5: 3.5e-5 vs 0.035 m (details.md P7).
- **P8 Silent. thick_frac is a thickness unless CELL_FRACTION; rnb is ignored for no-delay beds.** 0.2 meant as 20 %: 50× too little; rnb 3: still 5.0e-3 m (details.md P8).
- **P9 Silent. Delay thick_frac is ONE bed drained both sides (H = thick/2); rnb scales magnitude only.** 5×2 m as one 10 m bed: U(400 d) 0.444 vs 1.0; H = thick: RMSE 0.245 (details.md P9).
- **P10 Silent. Delay h0 is an offset from the aquifer head.** h0 10 typed absolute: +3.4 % (eff.), HEAD_BASED stops at 3.2 d; `elastic_inelastic_smoothing` alone −7 % (details.md P10).
- **P11 Silent. ndelaycells and time steps set delay accuracy.** RMSE(U) 3 cells 0.078, 19: 0.0085; 10 uniform steps 0.056; keep first-step Tv < 0.05 (details.md P11).
- **P12 Silent. Convertible water-table cells compact with the wrong sign; sgm/sgs act only via the water table.** WT falls 5 m: −6.9e-4 m (confined cells: right sign); layer below +41 % with sgm = sgs (details.md P12).
- **P13 Silent. CHD cells get no compaction.** CHD on the CSUB cell: 0.0 vs 2.5e-3 m; check FAILs interbeds in CHD cells (details.md P13).
- **P14 Silent. Geostatic stress counts only model cells: add overburden as sig0.** No sig0: σ'bot 40 m, −14 %; sig0 200: −1.2 %; sig0 propagates down (details.md P14).
- **P15 Silent. gammaw/beta are SI; kv is m/d.** Feet with SI defaults: water storage 3.28×; kv in m/s: U(400 d) 0.00086 or no convergence (details.md P15).
- **P16 Silent. A transient first period takes initial stress from strt.** strt 1 vs CHD 10: −2.0e-3 m instead of +2.5e-3; start with a steady period (details.md P16).
- **P17 Silent. Compaction is only in CSUB files/OBS; land subsidence = z-displacement of layer 1.** flopy interbed obs ids 0-based (+1); estress-cell is at the cell bottom (40 vs centre 15 m) (details.md P17).
- **P18 Silent. outer_dvclose alone leaves a budget imbalance; ~0-flow steps print 200 %.** 0.078 m³/d, 2.61 %; `rcloserecord [1e-4, strict]`: 0.042 % (details.md P18).
- **P19 Loud. STO ss must be 0 with CSUB (flopy STO default is 1e-5).** "Specific storage values in the storage (STO) package must be zero" (details.md P19).
- **P20 Loud. CSUB convergence failure with outer_dvclose 1e-8 and delay beds.** dvmax stalls at 1.35e-8; also kv in m/s and h0 offsets; use 1e-6 + rclose (details.md P20).
- **P21 Loud. Input limits.** thick > cell, CELL_FRACTION > 1, delay rnb < 1 or kv 0, even ndelaycells (details.md P21).
- **P22 Loud. OBS/flopy input.** Boundnames rejected for interbed-compaction, delay-head needs 2 ids, no `preconstress` type, boundname without `boundnames=True` (details.md P22).

## 3. Workflow

1. **Restate** in one block: layers and which are compressible, formulation (HEAD_BASED or effective
   stress, P2) and why, Ss or Cc/Cr (P3) per unit, interbeds (no-delay/delay, one-bed thickness + rnb,
   kv; P8, P9), pcs0 meaning (P1), overburden sig0 (P14), sgm/sgs, steady first period (P16),
   pumping and duration, all in m and d; plus the gwf-builder aquifer block with STO ss = 0 (P19).
2. **Size:** delay beds Tv = kv/Ssv·t/(thick/2)²; run to Tv ≥ 1 if "ultimate" is asked; first step
   Tv < 0.05, ndelaycells ≥ 19 (P11); keep compressible units below the water table (P12).
3. **Copy the template** (`coarse` skeletal only, `nodelay` interbeds + pcs0, `delay` Terzaghi,
   `subsidence` indices + delay + recovery). Keep IMS dvclose/rclose (P18, P20), all CSUB fileouts,
   OC HEAD/BUDGET ALL + printrecord, explicit cg_ske_cr/cg_theta/sgm/sgs, and the PITFALL comments.
4. **Check:** `python skills_v2/tools/check_all.py WS` (check_csub + check_gwf; direct call
   `scripts/check_csub.py WS`), plus the options that fit:
   `--pass csub:--stress-path` (coarse + no-delay compaction recomputed from the heads, confined cells),
   `--pass "csub:--terzaghi KV SSV B RNB DH [--icsub N]"` (delay bed after a head step; B = one bed),
   `--pass "gwf:--theis Q T S H0 R1 ... --tmin T"` with S = (Ske + θβγw)·b (P5); `gwf:--expect
   transient` counts the CSUB storage terms. A FAIL is fixed or reported; read every WARN.
   After editing the template or check: `python skills_v2/csub-builder/scripts/selftest.py --exe ./.bin/mf6`.
5. **Read** with `skills_v2/tools/mf6_read.py` (also re-exported by `skills_v2/csub-builder/tools_csub.py`):
   `land_subsidence(WS, x, y, time)` (+ = down; "all" for a series; no x/y = grid maximum),
   `csub_compaction(WS, kind="total|interbed|coarse|inelastic|elastic", time, cell)`,
   `interbed_compaction(WS, icsub)` (1-based; needs an OBS), `csub_storage(WS, t0=, t1=)` (m³ released),
   `terzaghi_compaction(t, kv, ssv, b, rnb, dh)`; heads with mf6_read `value_at` / `drawdown_at`.
6. **Report:** land subsidence at the requested points and times, its inelastic (permanent) part,
   compaction by unit (interbed vs coarse), delay-bed degree of consolidation, check results, the
   formulation and units, and WARNs about water-table or CHD cells.

## 4. Hand-offs

- Aquifer, wells, boundaries, heads/drawdown → gwf-builder (STO `ss=0`, `sy` still from STO).
- Well-bore heads with MAW → maw-builder (CSUB with MAW not tested here: check both budgets).
- DISV grids: not tested here and check_csub reads DIS only (say so; compare with a DIS twin).
- Solute or heat together with compaction: not tested here; say so.
