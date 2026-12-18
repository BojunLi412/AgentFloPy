---
name: uzf-builder
description: Build, run and check MODFLOW 6 unsaturated-zone flow (UZF) in FloPy — delayed recharge through a thick vadose zone, wetting-front travel time, ET from the unsaturated zone and the water table, rejected infiltration, groundwater seepage to land surface, and solute carried through the vadose zone (UZT). Use gwf-builder for the aquifer part and plain RCH when the delay does not matter; hand solute in the aquifer to gwt-builder.
---

# UZF builder

Start from `reference/uzf_template.py` (MF6 6.8.1, flopy 3.11.0; modes column, et, hillslope, uzt;
each passes `scripts/check_uzf.py`; column matches the kinematic-wave arrival to 0.3 %).
Read gwf-builder for the aquifer. Evidence for every pitfall and longer notes: `details.md`.
**Units:** m and DAYS; vks, finf, pet in m/d (cm/s × 864; mm/yr ÷ 365000; mm/d ÷ 1000).

## 1. Choose

| The user says | Implement as | Pitfalls |
|---|---|---|
| "recharge 300 mm/yr", thin or unknown vadose zone, only heads matter | **RCH** (gwf-builder), not UZF | UZF adds only delay, ET split, rejection |
| "delayed recharge", "thick unsaturated zone", "when does water reach the water table" | **UZF**: one cell per layer above the water table, `landflag=1` only on top, 0-based `ivertcon` chain, **NEWTON** | P1, P5, P6 |
| soil K, porosity, residual water content | `vks` (soil, not aquifer K), `thts`, `thtr`, `thti`, `eps` 3.5–14; STO `sy = thts − thtr` | P2, P3, P4 |
| "ET from the soil", "root zone", "extinction depth" | `simulate_et` + `unsat_etwc`; `pet`, `extdp`, `extwc` < wet θ | P9, P10, P20 |
| "ET from the water table", "phreatophytes" | add `square_gwet` (full PET to `extdp`) or `linear_gwet` | P9 |
| "runoff", "infiltration excess", "rain on saturated ground" | UZF `REJ-INF` (finf > vks, or water table within `surfdep`) | P7, P8 |
| "seepage", "springs on the hillslope", "waterlogging" | **DRN at land surface** (`elev = top`, `auxdepthname` over `surfdep`); `simulate_gwseep` not recommended | P12 |
| "nitrate / tracer leaches through the vadose zone" | GWT + **UZT** (`flow_package_name` = UZF pname), stacked UZF cells | P13 |
| "long-term average", "equilibrium" | transient UZF with `thti = theta_eq(finf)`, not a steady spin-up | P11 |
| vks, water contents, depth to water or finf not stated | **ask**; never reuse aquifer K as vks | P2 |
| ET in a stacked column (root zone deeper than the land cell) | period data for EVERY UZF cell: FINF / PET on the land cell, EXTDP / EXTWC on all | a cell without its own EXTDP draws no ET (P22) |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0; base case in details.md)

- **P1 Silent. Stacked UZF cells need NEWTON.** Without it the dry upper GWF cells get nothing: INFILTRATION 0, recharge 0, budgets 0 %; with NEWTON 322.5 d (details.md P1).
- **P2 Silent. UZF uses `vks`, not NPF `k`.** Copying aquifer K (10) into vks: arrival 167.9 d instead of 322.5, 48 % early (details.md P2).
- **P3 Silent. Brooks-Corey parameters set the delay; give thti deliberately.** eps 4 vs 3.5: 20 %; thti 0.15 > thtr drains 2 × finf in the first step, "arrival" 5 d (details.md P3).
- **P4 Silent. STO `sy` must equal thts − thtr.** sy 0.25 vs 0.30: water table +8.6 m, reaches land surface; 0.40: −9.7 m; check WARNs at ±0.005 (keep both if the problem states both) (details.md P4).
- **P5 Silent. `landflag = 1` only in the top cell of a column.** On all 3 stacked cells: INFILTRATION 18 vs 6 m³, 12 m³ vanish, GWF budget still 0 % (details.md P5).
- **P6 Silent. flopy `ivertcon` is a 0-based ifno; −1 = none.** ivertcon 0 in a 1-cell model: recharge 0 for 600 d; unchained stack: 121.6 d instead of 322.5 (details.md P6).
- **P7 Silent. finf is m/d.** finf 10 (mm/d typed as m/d): 1 m/d (= vks) reaches the water table after 14 d, 9 m/d rejected; check warns above 0.1 (details.md P7).
- **P8 Silent. `surfdep` controls rejection near land surface.** Water table 0.1 m deep: surfdep 0.05 → 0 % rejected, 0.5 → 100 %; keep 0.1–0.5 m and say it (details.md P8).
- **P9 Silent. ET needs the right keywords.** `simulate_et` with no GWET keyword → GWET 0, total ET −57 %; `square_gwet` gives UZET + GWET = PET·t exactly; PET in mm/d → 1824 m³ from 1 m² (details.md P9).
- **P10 Silent. `extwc` above the wet water content switches UZ ET off.** θ 0.178: extwc 0.10 → UZET = PET, 0.20 → 0 (details.md P10).
- **P11 Silent. A steady-state period does not fill the unsaturated zone.** The next transient period restarts from thti: 197.5 d instead of 70.5 d; `theta_eq(finf)` → 72.5 d (details.md P11).
- **P12 Silent. The water table rises above land surface with no outlet.** Hillslope, UZF only: 11 of 39 columns above land, 69 % rejected; add DRN at land surface (details.md P12).
- **P13 Silent. UZT: each UZF cell is one mixed reservoir; solute rides the wetting front.** C/C0 = 0.5 at 1072.5 d, not plug flow 2142 d; one 40 m cell peaks at 0.31, 10 cells 0.63 (details.md P13).
- **P14 Silent. RCH and UZF add up.** RCH 0.01 on a UZF cell doubled recharge; check FAILs any RCH unless `--allow-rch` (details.md P14).
- **P15 Silent. `INFILTRATION` is the applied finf, not recharge.** Recharge = GWF `UZF-GWRCH` (0.854 vs 3.0 m³ over 1500 d: 3.5 × too high); use `uzf_recharge()["gwrch"]` (details.md P15).
- **P16 Silent. `ntrailwaves` too small changes the answer.** 2 waves: recharge +46 %, default 7/40: +1.1 % vs 20/200; keep ≥ 7/40 (details.md P16).
- **P17 Silent. The UZF budget table reads 200 % on steps with ~zero flow.** Rates ~1e-11; judge only steps with flow (check skips < 1e-6 of max) (details.md P17).
- **P22 Silent. With ET on, give EXTDP to every stacked UZF cell.** Period data on the land cell only leaves EXTDP = 0 below it, so ET comes from the top cell: step 2b MPK09 load +21 %, time to 10 mg/L -13 % (details.md P22).
- **P18 Loud. Input limits.** surfdep 0, thti < thtr, thts ≤ thtr, vks 0, eps outside 3.5–14, ntrailwaves 1, too few nwavesets, 1-based ivertcon: each stops MF6 (details.md P18).
- **P19 Loud. finf < 0 crashes with NO ERROR REPORT.** `forrtl: error (65)`, exit 134; print the run buffer (details.md P19).
- **P20 Loud. `unsat_etae` crashes when θ falls to extwc.** `forrtl: error (72)`; hroot > 0 gives UZET 5 % of PET silently; prefer `unsat_etwc` (details.md P20).
- **P21 Loud. Convergence failures.** Hillslope without NEWTON; sy far below thts − thtr without NEWTON (details.md P21).

## 3. Workflow

1. **Restate:** grid and layers, aquifer K and the separate soil vks, thtr/thts/thti/eps and their
   source, depth to water, finf (m/d), PET/extdp/extwc and which ET parts, seepage outlet, duration
   and steps, all in m and d.
2. **Size:** KW arrival with `kinematic_arrival()`; run past it with steps of a few % of it
   (template: 1500 d, 5 d steps, 1080 d arrival). One UZF cell per layer above the deepest water
   table; stack cells for UZT (P13).
3. **Copy the template** (`--mode column` delayed recharge, `et` ET, `hillslope` seepage/rejection,
   `uzt` solute). Keep NEWTON, `sy = thts − thtr`, landflag on top only, 0-based ivertcon, 7/40
   waves, OC `printrecord BUDGET ALL`, no RCH, and the PITFALL comments that apply.
4. **Check:** `python skills_v2/tools/check_all.py WS`. For UZF models it passes `--allow-dry` to
   check_gwf automatically (vadose cells are dry by design; check_uzf checks that zone). Options:
   ```bash
   --pass "uzf:--kw FINF VKS THTR THTS EPS DEPTH [--thti THTI]"   # 1D column vs kinematic wave
   --pass "uzf:--et PET"                                          # UZET + GWET = PET
   --pass uzf:--expect-seep                                       # DRN / GWD seepage expected
   --pass "uzf:--kw ... --cinf C"                                 # UZT solute arrival (with --gwt)
   ```
   After editing template or check: `python skills_v2/uzf-builder/scripts/selftest.py --exe ./.bin/mf6`.
   A FAIL is a finding to fix or report; read every [WARN].
5. **Read results** with `skills_v2/tools/mf6_read.py`:
   `uzf_recharge(WS, t0=0, t1=T)` → gwrch (UZF-GWRCH, recharge to the water table), infiltration,
   rejected, uzet, gwet, net_recharge, uz_storage_increase (positive magnitudes; `time=` for rates);
   arrival: `r = uzf_recharge(WS, time="all")` then `time_to_threshold(r["time"], r["gwrch"], 0.5*finf*area)`;
   other terms (DRN seepage) with `budget_term`; heads / C at (x, y) with `value_at` / `series_at`.
6. **Report:** arrival time, recharge to the water table, net recharge (GWRCH − GWET − GWD),
   rejected infiltration and seepage (m³/d and % of finf), UZ storage change, heads, check results.

## 4. Hand-offs

- Aquifer flow, wells, rivers → gwf-builder. Solute in the aquifer only (no vadose delay) →
  gwt-builder with RCH + SSM.
- Routing rejected infiltration or seepage to streams/lakes needs MVR + SFR/LAK (sfr-/lak-builder);
  outside the verified template.
- Richards-equation physics (capillary rise, upward flow, contrasting layered soils) is not what
  UZF solves (kinematic wave, gravity drainage only); say so.
