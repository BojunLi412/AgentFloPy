---
name: recipes-builder
description: Verified multi-package MODFLOW 6 recipes for the couplings where several skills meet — stream depletion by a multi-layer MAW well with stream solute (SFR+MAW+GWT+SFT+MWT), lake-stream networks (LAK+SFR+MVR+RCH), vadose-zone recharge and seepage routed to a stream with solute (UZF+DRN+MVR+SFR+UZT+SFT+MVT), plume capture by a weak-sink well with particles (GWT+PRT), ATES doublets (MAW+GWE+MWE), coastal pumping with seawater intrusion (BUY+WEL), seasonal pumping and land subsidence (CSUB delay beds). Load whenever a request combines 3 or more packages or models, in addition to the skills of those packages.
---

# Recipes builder

Seven complete, verified scripts in `reference/recipe_<name>.py` (MF6 6.8.1, flopy 3.11.0), each
`--ws WS --exe MF6`: build, run, read the answers with `skills_v2/tools/mf6_read.py`, run its own
independent cross-checks, write `WS/answer.json`, exit 1 if a cross-check fails. Every recipe passes
`check_all.py` with 0 FAIL; `scripts/selftest.py` runs them all plus 10 negative controls.
The package skills still apply: the `PITFALL` comments cite their numbers (e.g. `sfr P10`) and this
skill's (`recipes P1`). Evidence and tested numbers: `details.md`. Units: m and d throughout.

## 1. Choose

| The user says | Recipe (copy, then edit the constants block) | Cross-checks it runs |
|---|---|---|
| "how much does the well deplete the stream", "solute from the river in the pumped water", multi-layer supply well | `recipe_stream_depletion_maw_gwt.py` | Hunt in the 1-layer limit (0.026 Q); MWT C = mass/volume rate; C = mix of the screened cells (2e-4) |
| "lake level", "lake outlet to a creek", "tributary into the lake", "gauge downstream" | `recipe_lake_stream_network.py` | network water balance from the STAGE file (2e-7); movers; gauge = outlet + gains |
| "delayed recharge", "seepage / runoff to the stream", "nitrate leaching to the stream", hillslope | `recipe_vadose_to_stream.py` | kinematic-wave arrival (1.6 %); stream load = sum of sources (4e-4); solute balance (0.01 %) |
| "which part of the plume reaches the well", "capture", "travel time", "pumped concentration" | `recipe_plume_capture_prt.py` | GWT mass fraction = particle fraction x weak-sink fraction (-5.8 %); mass balance |
| "ATES", "warm/cold well doublet", "seasonal heat storage", "extracted temperature" | `recipe_ates_doublet.py` | energy balance from gwe.ucn vs MAW rate x T (0.00 %); physical bounds |
| "pumping near the coast", "saltwater intrusion toe", "well salinity" | `recipe_coastal_pumping.py` | no-pumping limit = buy wedge 74.2 m (0.1 %); salt balance (0.00 %) |
| "land subsidence from pumping", "seasonal pumping", "clay compaction" | `recipe_subsidence_pumping.py` | Terzaghi on the head history (0.55 %); schedule; compaction = storage |
| a combination not listed | the closest recipe + the package skills | copy its cross-check pattern; run `check_recipes.py` |

## 2. Pitfalls (combination only; tested on MF6 6.8.1 / flopy 3.11.0; evidence in details.md)

- **P1 Silent. Every advanced flow package needs its transport counterpart in every transport model.** No SFT: pumped C 0.000 vs 7.75 mg/L; no UZT under MVT: solute never enters; check_recipes FAILs (details.md P1).
- **P2 Silent. One counterpart per flow package: a copied SFT that still names SFR-1 is accepted.** SFR-2's 7.03 m3/d leak at C = 0 (aquifer 0.000 vs 1.713); check_sfr (check_all) and check_recipes FAIL it (details.md P2).
- **P3 Silent. Rain on a lake is LAK RAINFALL; MF6 drops RCH in cells under a VERTICAL lake connection.** RCH 2955 of 3000 m3/d applied; rain as RCH: outlet -6.5 % wet, -13 % dry; check_props (check_all) and check_recipes FAIL it when the lake has no LAK RAINFALL (details.md P3).
- **P4 Silent. No INFLOW on a reach fed by MVR (lake outlet, diversion).** Leftover template INFLOW 5000: gauge 5491 vs 502 m3/d, the network balance still closes (details.md P4).
- **P5 Silent. Read each answer from its feature file, not from a cell.** Pumped C: well-cell 21.3 vs MWT 7.75 mg/L; outlet = LAK TO-MVR; uzf_recharge "rejected" 0.003 vs 13 806 m3 moved by MVR (details.md P5).
- **P6 Silent. GWT porosity must equal STO sy where the water table moves.** Porosity 0.35 / sy 0.30: concentrations hold 3.8 % more mass than the GWT budget took in; equal: 0.00 %; check_recipes WARNs (details.md P6).
- **P7 Silent. With UZF, start the DRN seepage face at top - surfdep.** DRN elev = top never drained (0.0 vs 18.9 m3/d seepage) because UZF rejection keeps the water table below land (details.md P7).
- **P8 Silent. PRT stop-zone capture of a weak sink is an upper bound.** 46.7 % of the particles end in the well, 18.2 % of the plume mass; x weak-sink fraction 0.41 gives 19.3 % (details.md P8).
- **P9 Silent. Seasonal injection: set the injection temperature of each well in the period it injects.** Set only in period 1: the cold well injects 0 C, extracted 5.74 vs 8.93 C (details.md P9).
- **P10 Silent. Convert W to J/d in every package and report J/d as W.** CND in W: recovery 0.867 vs 0.855; energy rates from the readers are J/d (145 kW = 1.25e10 J/d) (details.md P10).
- **P11 Silent. Start the stressed run from the spin-up's final heads AND concentrations.** Cold start: toe at 1 yr 47.6 vs 85.7 m, well C at 5 yr 1.19 vs 2.54 kg/m3; the 10-yr toe hides it (details.md P11).
- **P12 Silent. Stress-period data persist: write a block for every season.** No winter WEL block: winter pumped 4 x the plan, subsidence +4.4 %; check_all passes (details.md P12).
- **P13 Silent. Seasons restart the delay-bed load: keep the first step of every period short.** 1 step per season: subsidence -11.5 % after year 1; check_csub only WARNs (details.md P13).
- **P14 Loud. A model coupled by FMI must use the flow run's time steps when that run has several.** "TIME DISCRETIZATION IN BUDGET FILE IS INCOMPATIBLE"; FMI and exchange gave identical particles (details.md P14).
- **P15 Loud. A one-reach SFR with SFT crashes MF6 after the last step.** "forrtl: severe (153)", no Normal termination; split it into two reaches (details.md P15).
- **P16 Loud. Size the solver for the most demanding package in the combination.** GWT TVD + UZT + MVT: outer_maximum 100 fails at day 276, 300 converges; LAK/MVR 500, CSUB rclose strict (details.md P16).

## 3. Workflow

1. **Restate** the whole model in one block: grid, every package with its skill (their restate
   lists), how they are coupled (MVR movers, exchange or FMI), the transport counterpart of every
   advanced package (P1, P2), the stress-period schedule (P12), m and d.
2. **Copy the recipe** that fits (§1) into the run folder, edit only the constants block first, keep
   every `PITFALL` comment; add packages following their skills and the recipe's patterns.
3. **Run** `python recipe_<name>.py --ws WS --exe MF6`; it prints `answer.json` and its cross-checks.
   A failed cross-check is a finding: fix it or report it.
4. **Check:** `python skills_v2/tools/check_all.py WS` with the recipe's `CHECK_ALL_ARGS` (a dict:
   one call per sub-simulation), then `python skills_v2/recipes-builder/scripts/check_recipes.py WS`
   (counterparts, rain on lakes, MVR inflows, porosity vs sy, PRT stop zones, grids).
5. **Read** with `mf6_read.py`: `sfr_leakage`, `sfr_flow`, `lak_stage`, `mvr_rates`, `maw_flows`,
   `pumped_concentration`, `feature_temperature`, `uzf_recharge` (not its `rejected` with MVR, P5),
   `land_subsidence`, `interbed_compaction`, `budget_term` (exactly as each recipe does).
6. **Report:** the answers with units and times, every cross-check number, the check_all and
   check_recipes verdicts, and the limits stated in the recipe (grid Pe, confined approximation).

## 4. Hand-offs

- Each package: its own skill (gwf, gwt, gwe, prt, maw, sfr, lak, uzf, mvr, gwe-adv, buy, csub);
  DISV grids: disv-builder (no recipe is on DISV); IST in a recipe: ist-builder (not combined here).
- Not covered: MVR between models, MAW as an MVR receiver, BUY with LAK/SFR, CSUB with MAW; say so.
