# Recipes builder: details

Evidence for every pitfall in SKILL.md §2 (same numbers), the setup and results of every recipe, and the
issues found in the shared tools. Tested on MF6 6.8.1 / flopy 3.11.0, Python 3.12. "Selftest" =
`scripts/selftest.py` (7 recipes, check_all, check_recipes, 10 negative controls N1-N10).

## Recipes: setup, answers, cross-checks (all: check_all 0 FAIL, check_recipes 0 FAIL)

| recipe | setup | answers | independent cross-checks |
|---|---|---|---|
| stream_depletion_maw_gwt | 3 layers (10 m K 10 / 5 m K 0.05 / 15 m K 20), Ss 5e-4, 71 x 71 graded cells (10 m core); SFR in layer 1 (rtp 25 m, lambda = rhk·rwid/rbth = 5 m/d, 20 000 m3/d at C = 50 mg/L); MAW r 0.15 m in layers 1 + 3, 100 m away, -1500 m3/d for 365 d (100 steps, x1.05); GWT + SFT + MWT, n 0.25, TVD | depletion 0.535 / 0.692 / 0.822 / 0.921 Q at 10 / 29 / 101 / 365 d; pumped C 0.000 / 0.000 / 0.602 / 7.754 mg/L; inflow L1 388.4, L3 1111.6 m3/d | 1-layer limit vs Hunt: max 0.0258 Q (t >= 1 d), 365 d 0.9614 vs 0.9530; MWT mass/volume rate = MWT C (0.0); C = inflow-weighted cell C, max 2.1e-4 |
| lake_stream_network | 1 layer 25 x 25 x 100 m, K 5, confined; lake 9 cells (bottom 16 m, bedleak 0.1/d), weir 18.0 m x 5 m; tributary 6 reaches -> MVR -> lake; outlet -> MVR -> 16-reach main stem; RCH off the lake; spin-up, wet 120 d, dry 245 d | stage 18.031 (wet) / 18.006 m (dry); outlet 4186.5 / 345.1 m3/d; gauge (reach 18) 5655.9 / 501.9 m3/d | network balance with dV from the stage file: residual 0.000 of 943 781 m3 (4.8e-10); movers 0.0; gauge = outlet + gains 501.919 vs 501.915 |
| vadose_to_stream | 1 km x 100 m strip, land 40 -> 16 m, 8 layers, K 2, Newton; UZF stacks (vks 0.5, thtr 0.05, thts 0.35, eps 3.5, thti = theta_eq(finf0)); finf 0.5 -> 2 mm/d at day 1 with C = 1; DRN at top - surfdep and UZF rejection -> MVR -> 2-reach SFR; GWT + UZT + SFT + MVT, porosity = sy = 0.30 | upslope arrival 207.2 d (depth 15.6 m); recharge 226 m3/d at 250 d; stream load 5.39 / 13.3 / 45.4 / 75.2 g/d at 250 / 500 / 1000 / 1500 d; rejected 28.3, seepage 18.9 m3/d | KW arrival 207.2 vs 210.6 d (1.6 %); load = sources, max 3.8e-4; solute balance residual 15 g of 292 500 (0.01 %) |
| plume_capture_prt | 1 layer 61 x 41 x 10 m, K 10, b 10, gradient 1/300; leachate RCH 0.5 mm/d at 100 g/m3 on 15 cells; WEL -2 m3/d 200 m down-gradient; GWT 6000 d (120 steps) alpha 0.5/0.05; PRT by FMI, 1500 particles over the source, stop zone | 46.7 % of particles end in the well (median travel 1439 d, 1247-1677); weak-sink fraction w 0.41; plume mass captured 18.2 %; pumped C 6.82 g/m3 | f_mass vs f_part·w: 0.1818 vs 0.1930 (-5.8 %; alpha_T 0.1: -8.8 %, 0.01: -3.8 %); pumped C = cell C; mass balance 0.1 g of 450 000 |
| ates_doublet | 2 layers (20 m), K 20, n 0.3, 45 x 45 graded cells, gradient 5e-4; MAW warm + cold (r 0.1 m, 2 connections each) 100 m apart, 500 m3/d, 3 years of 182.5-d seasons (30 steps); inject 18 C (summer) / 6 C (winter), ambient 11 C; GWE + MWE (ktf 1.5 W/m/C x 86400) | extracted 14.02 / 14.77 / 15.12 C (winters 1-3), 9.23 / 8.93 C (summers 2-3); stored +2872 GJ (end summer 3) / -1322 GJ (end winter 3); warm-well recovery 0.855; heating 145 kW | energy balance (gwe.ucn vs MAW rate x T + CHD): residual 0.028 GJ of 23 369 GJ moved (0.00 %); bounds |
| coastal_pumping | buy-builder wedge (B 20 m, 110 x 40 cells, K 10, n 0.3, q 0.5 m2/d); spin-up 5475 d; then WEL -0.2 m2/d 100 m inland, screen -10..-20 m, 10 yr (365 steps) from the spin-up state | toe 74.24 m -> 85.7 / 95.7 / 102.4 / 103.8 m at 1 / 2 / 5 / 10 yr (moved 29.6 m); well C 0 / 0 / 2.54 / 3.02 kg/m3 (8.6 % seawater at 10 yr) | no-pumping toe 74.24 vs 74.2 m (0.1 %), drift 0.02 m; check_buy --wedge 7.6 % vs Glover + Pool-Carrera; salt balance residual 0.01 kg of 19 724 |
| subsidence_pumping | 3 layers (50 m K 10 / 20 m clay K 0.01 / 60 m K 15), 25 x 25 graded cells, HEAD_BASED; no-delay beds in the clay (16 m, ssv 5e-4); delay beds in layer 3 (4 m x 3, ssv 1e-3, kv 1e-5); WEL layer 3: 4000 m3/d summer (180 d) / 1000 winter (185.25 d), 4 yr, 20 steps x1.2 per season | subsidence at the well 0.054 (y1) -> 0.0656 m (end), 1 km away 0.0083 m; inelastic share 0.999; compaction L2 0.0164, L3 0.0492 m | Terzaghi superposed on the head history (limit: mean rate, no seasons): RMSE 0.55 % of 0.0308 m (check_csub step Terzaghi RMSE(U) 0.0119); schedule 1.6e-16; volume = storage 80 133.2 m3 |

Runtimes on a loaded 4-core login node: recipes 7-67 s each; check_all 5 s - 6 min (vadose_to_stream:
check_mvr reads 23 478 mover rows); the whole selftest about 25 min.

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 A transport model needs the counterpart of every advanced flow package

stream_depletion without SFT: the stream loses 1382 m3/d into the aquifer at C = 0: pumped C 0.000 vs
7.7545 mg/L, aquifer max 0.0 vs 48.98; check_all FAILs ("stream leakage carries solute", check_sfr) and
check_recipes FAILs (selftest N1). vadose_to_stream without UZT (MVT present): no solute ever enters
(stream load 0.000 vs 75.2 g/d at 1500 d); check_mvr FAILs ("every advanced MVR package has its UZT").
uzf-builder template `uzt` with UZT removed and no MVR: aquifer C max 0.0 (should reach 1). check_all
passed it before 2026-09-30 (check_uzf only got `--gwt` when UZT existed); now check_all gives check_uzf
`--gwt` for every coupled GWT and check_uzf FAILs ("UZF recharge carries solute"); check_recipes FAILs (N10).
MAW without MWT: in stream_depletion (pumping only, no cross-flow: all connection flows >= 0) the pumped
C is identical (7.7545 with and without MWT, the SSM path); check_maw FAILed it ("injected water enters
at C = 0") before 2026-09-30, now it reads the MAW budget like check_recipes and FAILs only when water flows
from the well into the aquifer (injection or cross-flow). With injection or cross-flow MWT is required (maw P11: 0.03 vs 510.65 g).
Detection: check_recipes.py check 1.

### P2 One counterpart per flow package; a copied block that still names the first package is accepted

Two 3-reach losing streams (SFR-1 100 m3/d, SFR-2 500 m3/d) each with an SFT; SFT-2 copied with
`flow_package_name="SFR-1"`: Normal termination. SFT-2 is solved on SFR-1's flows; SFR-2 has no
transport, so its 7.03 m3/d leak enters at C = 0: aquifer C under SFR-2 0.000 vs 1.7126, and the solute
of SFT-2 (C 10) enters under SFR-1 (1.837 vs 0.167). check_all: check_sfr check 9 PASSed for SFR-2 before
2026-09-30 ("GWT terms ['SFT']": any SFT term counted) - a miss; now it requires an SFT whose
FLOW_PACKAGE_NAME is the SFR package and FAILs ("no SFT names FLOW_PACKAGE_NAME SFR-2"). check_recipes
FAILs both packages (N9).

### P3 Rain on a lake is LAK RAINFALL; MF6 drops RCH in cells under a VERTICAL lake connection

lake_stream_network with recharge 0.0005 m/d also on the 9 lake cells: RCHA 2955.0 m3/d, the same as with
the lake cells masked (591 cells x 5 m3/d); array RCH and list RCH alike, and the same model without LAK
applies 3000.0. So RCH cannot double-count rain on the lake, but "rain on the lake as RCH" (no LAK
RAINFALL) gives the lake no rain at all: outlet 3916.1 vs 4186.5 m3/d wet (-6.5 %), 299.9 vs 345.1 dry
(-13 %), rain 0 vs 43 425 m3; network balance and the movers pass. check_recipes FAILs (N2), and since
2026-09-30 so does check_all: check_props (registered for RCHA) finds "recharge applied 2955 of 3063 m3/d". EVT on lake cells is checked the same way (untested).
Both FAIL only when the lake has no LAK RAINFALL (EVAPORATION for EVT): RCH everywhere plus LAK RAINFALL is
a correct model, because the RCH under the lake is dropped, not added (bench MPK08: RCHA on all 600 columns
and LAK RAINFALL/EVAPORATION, 48 lake cells, answer correct); then both report an INFO.

### P4 No INFLOW on a reach that MVR feeds from a lake outlet or another reach

The mvr template's `sfr_package` puts INFLOW (5000 m3/d by default) on the first reach of every chain.
Left on the main stem below the lake outlet: gauge 5491.5 vs 501.9 m3/d (dry), 10 649 vs 5656 (wet);
lake stage unchanged to 0.2 mm; the network water balance still closes (it is a real external inflow) and
check_all passes. The recipe's gauge cross-check (gauge = outlet + reach gains) FAILs (N3);
check_recipes WARNs (an INFLOW can be intended).

### P5 Read each answer from its feature file and the right budget term

- Pumped C of a multi-layer well: gwt.ucn at the well cell, layer 1: 21.61 mg/L; MWT well C (the mix of
  layers 1 and 3): 7.7545 mg/L (2.8 x). `pumped_concentration(ws, "MAW-1")` reads the MWT file.
- Lake outlet with a FACTOR 1 mover: LAK EXT-OUTFLOW 0.0005 m3 over the run; the outlet flow is LAK
  TO-MVR (= `mvr_rates(ws, provider="LAK-1")`, 4186.5 m3/d wet).
- UZF rejected infiltration routed by MVR is booked as REJ-INF-TO-MVR: `uzf_recharge(ws)["rejected"]`
  reads only REJ-INF: 0.003 m3 vs 13 806 m3 moved to the stream over 1500 d, and its
  `actual_infiltration` 292 500 instead of 278 694 m3 (a reader gap). Use `mvr_total(ws, provider="UZF-1")`.
- Rejected infiltration carries the INFILTRATION concentration (C = 1), not the UZT cell C: the stream
  load cross-check closes to 3.8e-4 only with C_INF.
- Stream C is the SFT file (gwt.sft.ucn), lake stage the LAK stage file, MWE well T `feature_temperature`.

### P6 GWT porosity must equal STO sy where the water table moves

MF6 GWT rebuilds the old water volume of a cell from the new one and the GWF storage flow (STO-SS +
STO-SY), so a water table moving through cells with MST porosity != STO sy leaves the concentration field
inconsistent with the GWT budget (which still prints 0 %). vadose_to_stream with porosity = thts 0.35 and
sy = thts - thtr 0.30: mass in gwt.ucn (C x n x saturation x V, saturation from DATA-SAT) 220 084 g vs
GWT cumulative storage 212 102 g at 1500 d (+3.8 %; +2.8 % with UPSTREAM; +4.3 % with RCH + aux C
instead of UZF: not a UZT effect); porosity 0.30: 45 408.0 vs 45 408.7 g (0.00 %). The recipe's solute
balance FAILs (N4: residual 21 163 g of 292 500, 7.2 %), check_recipes WARNs. A WARN, not a FAIL: porosity
and sy are different physical quantities and a problem may state both (bench HPK08: porosity 0.30, sy 0.25
given, answer correct); match them when the problem leaves the choice open. The uzf-builder template `uzt` mode has the same
mismatch (0.35 vs 0.30) but a GHB holds its water table, so it is not affected.

### P7 With UZF, start the DRN seepage face at top - surfdep

DRN with `auxdepthname` starts draining at ELEV and is fully on at ELEV + DDRN. UZF rejects all
infiltration once the water table is within surfdep (0.5 m) of land surface, so the water table stayed
0.28-0.5 m below land at the toe and the uzf-template DRN (ELEV = top, DDRN = surfdep) drained 0.0 m3/d
for 1500 d (rejected 41.5 m3/d). ELEV = top - surfdep, DDRN = surfdep: seepage 18.9 + rejected 28.3 m3/d.
No check flags it (a DRN that never flows is legal); check_mvr WARNs that those movers moved 0.

### P8 PRT stop-zone capture of a weak sink is an upper bound

plume_capture_prt: 700 of 1500 particles (46.7 %) end in the well cell (stop zone), but the cell keeps
only w = |Q| / inflow = 2 / 4.837 = 0.41 of the water entering it; GWT: 18.2 % of the source mass leaves
through the well. f_part x w = 19.3 %, -5.8 % from GWT (alpha_L/alpha_T 1/0.1: -8.8 %; 0.5/0.01: -3.8 %;
the rest is transverse and numerical dispersion; 4 particles per cell side gave a coarse 0.500). Without
the stop zone 0 particles end in the well (all pass through, prt P1): check_all FAILs (check_prt --well)
and check_recipes FAILs (N5).

### P9 Seasonal injection: set the injection temperature of each well in the period it injects

ates_doublet with the MWE `rate` temperature given only in period 1 (warm well 18 C): the cold well
injects at 0 C every winter: extracted 5.74 vs 8.93 C (summer 3), 6.71 vs 9.23 (summer 2); stored energy
-4450 vs -1322 GJ. check_all FAILs (check_gwe_adv "every inflow has a temperature: MWE 2 RATE", bounds
[1.6e-05, 18]); the recipe energy balance FAILs (-25.4 %) (N6). MWE period settings persist per well, so
one entry per injecting well and season is enough.

### P10 Convert W to J/d in every package; report J/d rates in W

ates_doublet with CND ktw/kts left in W/m/C (0.58, 2.5): recovery 0.867 vs 0.855, winter-3 T 15.20 vs
15.12 C; check_gwe FAILs the unit check. MWE ktf in W (1.5): no change to 3 decimals (bore conduction is
small next to 500 m3/d), check_gwe_adv FAILs "ktf in J/d/m/C". Reader energies are J/d: the winter-3
heating rate 1.252e10 J/d = 145 kW; printed as W it would read 12.5 GW.

### P11 Start the stressed run from the spin-up's final heads AND concentrations

coastal_pumping with the pumping run started from C = 0 (heads from the spin-up): toe 47.6 vs 85.7 m at
1 yr, 71.6 vs 95.7 at 2 yr; well C at 5 yr 1.19 vs 2.54 kg/m3; at 10 yr 103.80 vs 103.84 m and 2.96 vs
3.02, so the reported "toe movement" (29.56 vs 29.59 m, from the spin-up toe) hides it. check_all passes;
the recipe's salt balance (mass change from the spin-up field) FAILs (N7: residual -9426 kg, -32.5 % of the salt moved).

### P12 Stress-period data persist: write a block for every season

subsidence_pumping with WEL blocks only for the summers: the summer rate (-4000) continues through every
winter: winter volume 4 x the plan (cross-check "pumped volume per season" max rel diff 3.0, FAILs, N8),
subsidence at the well 0.0685 vs 0.0656 m (+4.4 %), inelastic share 0.967 vs 0.999. check_all passes
(check_csub, check_gwf: every balance closes).

### P13 Every season restarts the delay-bed load: keep the first step of each period short

subsidence_pumping with 1 step per season (first-step Tv 0.46): subsidence at the well 0.0478 vs 0.0540 m
after summer 1 (-11.5 %), 0.0639 vs 0.0656 m at the end (-2.6 %); 3 steps per season: -3.2 % / -0.7 %.
check_csub only WARNs ("first time step of a period is long for the delay beds, Tv up to 0.463").
The recipe uses 20 steps x 1.2 (first step ~1 d, Tv 0.0025).

## Loud pitfalls (MF6 stops or crashes)

### P14 A model coupled by FMI must use the flow run's time steps when that run has several per period

plume_capture_prt: the flow simulation (GWF + GWT, 6000 d in 120 steps) writes 120 budget records; a PRT
simulation with the prt template's TDIS (1 step), 1 step of 6000 d or 60 steps stops: "TIME
DISCRETIZATION IN BUDGET FILE IS INCOMPATIBLE WITH TIME DISCRETIZATION IN COUPLED MODEL. IF THERE IS MORE
THAN ONE TIME STEP IN THE BUDGET FILE FOR A GIVEN STRESS PERIOD, BUDGET FILE TIME STEPS MUST MATCH ...".
(A flow run with one step per period can be read with any steps: the prt template.) PRT inside the same
simulation (GWF + GWT + PRT, GWF6-PRT6 exchange, EMS after both IMS) gave identical results: 0.4667 in
the well, median 1439.4 d. With FMI, check_all needs the folders named gwf/ and prt/ (check_prt layout).

### P15 A one-reach SFR with SFT crashes MF6 6.8.1 after the last time step

vadose_to_stream with a single reach (`connectiondata [[0]]`): all 300 steps solve, outputs are written,
then "forrtl: severe (153): allocatable array or pointer is not allocated", no Normal termination.
Reproduced in a 5-cell model (1 reach: crash; 2 reaches: Normal termination); GWF-only and GWT without SFT
run. sfr-builder calls the one-reach "zero connections" warning harmless: it is, without SFT. Fix: split
the reach (two reaches of half the length in the same cell).

### P16 Size the solver for the most demanding package of the combination

vadose_to_stream GWT (TVD + UZT + SFT + MVT): `outer_maximum` 100 failed to converge at step 55 of
period 2 (t = 276 d, seepage starts): "Simulation convergence failure", both with outer_dvclose 1e-8 and
1e-6; 300 converges (UPSTREAM also converges). lake_stream_network (LAK bedleak 0.1 + MVR) converged with
the MF6 MODERATE default `outer_maximum` as well (identical answers), but keep lak-builder's 500 (P16 there:
734 outer iterations at bedleak 1). CSUB delay beds: outer_dvclose 1e-6 + rcloserecord [1e-4, strict]
(csub P18/P20); BUY: rclose 1e-6, MXITER 1 (buy P8/P13); these rules are per package, the combination
takes the strictest of each setting.

## Notes

### Check commands per recipe (CHECK_ALL_ARGS in each recipe)

| recipe | check_all |
|---|---|
| stream_depletion_maw_gwt | `WS --pass "gwt:--cmin 0 --cmax 50" --pass sfr:--manning` (also checks WS/limit_single_layer) |
| lake_stream_network | `WS --pass "lak:--expect transient"` |
| vadose_to_stream | `WS` (check_mvr: one WARN per mover idle in some period, see below) |
| plume_capture_prt | `WS --pass "prt:--well 305 205" --pass "gwt:--cmin 0 --cmax 100"` |
| ates_doublet | `WS --pass "gwe:--tmin 6 --tmax 18" --pass "gwe_adv:--tmin 6 --tmax 18"` |
| coastal_pumping | `WS/no_pumping --pass "buy:--wedge 0.5 10 20 20 --cmin 0 --cmax 35"`; `WS/pumping --pass "buy:--cmin 0 --cmax 35"` |
| subsidence_pumping | `WS/seasonal --pass csub:--stress-path`; `WS/limit --pass "csub:--stress-path --terzaghi 1e-5 1e-3 4 3 2.567 --icsub 794"` |

Then `python skills_v2/recipes-builder/scripts/check_recipes.py WS` (0 FAIL on all seven).

### Shared-tool issues found (all fixed on 2026-09-30; regression cases in tools/test_check_all.py)

False alarms (FAIL on a correct model), now fixed:
- check_buy `.rho file = EOS(C of previous step)` compared the last .rho with the previous SAVED C record;
  with GWT OC `("CONCENTRATION", "FREQUENCY", 10)` it FAILed (1.02 kg/m3 no_pumping, 0.272 pumping). Now it
  compares only when C is saved at the previous time step, else [SKIP] (case fixes/buy_rho_saved_every_10).
- check_buy `SSM lists WEL-2` FAILed a pumping-only WEL with an aux CONCENTRATION column but no SSM entry
  (fields identical, max |dC| 0.0). Now only packages that can inject (a WEL with a rate > 0; not DRN/EVT)
  need SSM (fixes/buy_pumping_wel_aux_no_ssm).
- check_sfr `GWF 'SFR' term == -(SFR 'GWF' term)` with two SFR packages read the first 'SFR' record of
  gwf.cbc (aquifer 6.6574 vs stream -7.0305 for SFR-2). Now it matches paknam2 (fixes/sfr_two_packages).
- check_maw check 9 FAILed a multi-connection MAW without MWT/SSM that only extracts, without cross-flow
  (same pumped C 7.7545 with and without MWT). Now it FAILs only if water flows from the well into the
  aquifer at some connection and step (fixes/maw_extract_no_mwt).
Errors without a verdict, now fixed:
- check_sfr `--depletion` with a MAW pumping well: AttributeError (`get_package("wel")` is None). Now it
  takes the pumping start from the MAW RATE setting
  (recipes/stream_depletion_maw_gwt/limit_single_layer#depletion: Hunt within 0.03 Q).
Misses (a wrong model passed), now caught by check_all:
- UZF + GWT without UZT (and no MVR): check_all gives check_uzf `--gwt` for every coupled GWT, and check_uzf
  FAILs "UZF recharge carries solute" when UZF recharge reaches the water table (negative/N10).
- A copied SFT naming another SFR package: check_sfr check 9 requires one SFT per SFR package, naming it
  (negative/N9).
- Rain on a lake given as RCH (P3) is now caught by check_props ("recharge applied").
- check_recipes.py itself is registered in check_all (key `recipes`, `--only-ws`, on every simulation with a
  coupled GWT/GWE, MVR, LAK + RCH/EVT or PRT), so check_all now also FAILs porosity != sy (P6) and WARNs on
  INFLOW on an MVR-fed reach (P4).
- Still misses: seasons without WEL blocks (P12), cold restart (P11).
Noise, fixed: check_mvr WARNed once per idle mover and period (137 lines for the 78 hillslope movers of
vadose_to_stream); now one line per mover with the count of idle periods.
Still noise: check_buy "density lag at the last step" WARN (4.2 % of drho) on the steady wedge (toe drift 0.02 m).
Reader gaps (mf6_read), fixed:
- `uzf_recharge` "rejected" now includes REJ-INF-TO-MVR (P5; separate key `rejected_to_mvr`), so
  "actual_infiltration" is right when rejected infiltration is moved.
- `budget_term(<model>.lst, ...)` parses a 3-digit exponent printed without the E (`6.4601-100`).
- `pumped_concentration` for MAW+MWT returns the MWT file C: correct; the recipe's mass/volume-rate check
  matches it exactly (0.0), so it is a consistency check of the files, not of MF6.

### Suggested tools/test_check_all.py CASES

Valid (0 FAIL): `recipes/stream_depletion_maw_gwt` (P with the gwt/sfr passes above),
`recipes/lake_stream_network` (`lak:--expect transient`), `recipes/vadose_to_stream`,
`recipes/plume_capture_prt` (`prt:--well 305 205`), `recipes/ates_doublet`, `recipes/coastal_pumping/no_pumping`
(`buy:--wedge 0.5 10 20 20`), `recipes/coastal_pumping/pumping`, `recipes/subsidence_pumping/seasonal`,
`recipes/subsidence_pumping/limit` (`csub:--terzaghi 1e-5 1e-3 4 3 2.567 --icsub 794`).
Negative: `negative/N1_no_sft` -> "stream leakage carries solute"; `negative/N5_no_stop_zone` ->
"no particle passes through the well cell" (`prt:--well 305 205`); `negative/N6_injection_T_first_period`
-> "every inflow has a temperature"; `negative/N10_uzf_without_uzt` -> "UZF recharge carries solute";
`negative/N9_copied_sft` -> "no SFT names FLOW_PACKAGE_NAME SFR-2". False-alarm regressions (tools/
test_check_all.py fixes/): coastal_pumping with C saved every 10 steps (check_buy .rho), a pumping WEL-2 with
aux and no SSM (check_buy SSM), two SFR packages (check_sfr GWF 'SFR' term), MAW without MWT (check_maw).

### Writing a new combination

Copy the closest recipe; keep its structure: constants block (m, d), `build(ws, exe, **pitfall_switches)`,
`run`, `answer(ws)` with mf6_read readers, `cross_check(ws, ans)` with at least one check that does not
reuse the number it checks (a balance from a different file, a limit case, an analytical sub-solution),
`CHECK_ALL_ARGS`, and `answer.json`. Then check_all and check_recipes.
