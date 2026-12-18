---
name: mvr-builder
description: Build, run and check the MODFLOW 6 water mover (MVR) in FloPy — routing water that one package removes to another package: a lake outlet into a stream (LAK → SFR), a stream diversion into a lake or onto the land surface (SFR → LAK / UZF), pumped groundwater delivered to a stream or to irrigation (WEL/MAW → SFR, WEL → UZF), rejected infiltration or seepage to a stream (UZF → SFR), drain discharge to a stream (DRN → SFR); FACTOR/EXCESS/THRESHOLD/UPTO rules; MVT (solute) and MVE (heat) carried with the moved water. Load with gwf-builder and the skills of the packages it connects (sfr-, lak-, maw-, uzf-builder; gwt-/gwe-builder for MVT/MVE).
---

# MVR builder

Template `reference/mvr_template.py` (MF6 6.8.1, flopy 3.11.0), modes well, uzf, drn, lak, mvt,
mve; each passes `scripts/check_mvr.py` and an exact mover balance; `scripts/selftest.py` runs them
plus four planted pitfalls that must FAIL (~35 s). Readers: `tools_mvr.py`. The connected packages
keep their own pitfalls (sfr-, lak-, maw-, uzf-builder). Evidence and sign tables: `details.md`.

**Units:** m and d. FACTOR = a FRACTION of the provider rate; EXCESS/THRESHOLD/UPTO values are RATES
in m³/d. ids: flopy 0-based (+1 written); provider = WEL/DRN list ROW, MAW well, UZF cell, SFR reach,
LAK OUTLET; receiver = SFR reach, LAK lake, MAW well, UZF cell.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "lake spills / overflows into the creek" | LAK outlet (`noutlets`, `time_conversion=86400`) → MVR → SFR reach | lak mode; UPTO caps it, the rest leaves by the outlet (P2) |
| "creek drains into the lake", "diversion to a lake" | SFR reach → MVR → LAK lake, FACTOR 1 (or a fraction) | lak mode; SFR provider = reach outflow |
| "diversion onto fields", "stream water for irrigation" | SFR reach → MVR → UZF cells (vks·A caps what infiltrates) | uzf mode (UPTO 15); P10 |
| "pumped water discharged to the river", "augmentation well" | WEL or MAW → MVR → SFR, FACTOR 1 or UPTO a rate | well mode; P5, P6, P7 |
| "groundwater used for irrigation" | WEL → MVR → UZF cells (FACTOR fractions ≤ 1 in total) | uzf mode; P4, P10 |
| "runoff / rejected infiltration / seepage reaches the stream" | UZF → MVR → SFR (seepage needs `simulate_gwseep`) | uzf mode; P10 |
| "tile drains / drain water to the ditch" | DRN → MVR → SFR | drn mode; EXCESS/THRESHOLD P2 |
| "only the flow above X", "all or nothing above X", "at most X" | EXCESS X / THRESHOLD X / UPTO X (rates) | P1, P2 |
| "60 % of it", "all of it" | FACTOR 0.6 / 1.0 | P1, P4 |
| solute / temperature in the moved water | GWT + MVT (GWE + MVE) + SFT/LKT/MWT/UZT (SFE/LKE/...) on every advanced package | mvt / mve modes; P9, P14 |
| destination, amount rule or schedule not stated | **ask** | never guess FACTOR vs a rate |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0 unless mf6io rule; evidence in details.md)

- **P1 Silent. FACTOR is a fraction, EXCESS/THRESHOLD/UPTO values are rates.** FACTOR 600 moved all 1000 m³/d (capped, no message); UPTO 0.6 moved 0.6 instead of 600 (details.md P1).
- **P2 Silent. EXCESS moves only the part above Qs, THRESHOLD all or nothing, UPTO a cap; the rest stays on the provider's route.** DRN 92.509 → 42.509 and 59.427 → 50; lake UPTO 800: 1869.7 m³/d left as EXT-OUTFLOW (details.md P2).
- **P3 Silent. MVR period data persists.** No period-2 block: still 600 m³/d moved; an empty block (flopy `{1: []}`) stops it; flopy `set_data` keeps old periods (details.md P3).
- **P4 Silent. Movers from one provider run in order: FACTOR on the total (capped), others on what is left.** UPTO 600 + UPTO 600 → 600 + 400; FACTOR 0.5 then THRESHOLD 600 → 500 + 0 (details.md P4).
- **P5 Silent. A WEL/DRN provider id is the list ROW of the current period.** A well inserted first in period 2: the reused mover moved 120 from it instead of 600 (details.md P5).
- **P6 Silent. A WEL provider moves only what it pumps.** Injection → 0; auto_flow_reduce: 17 842 → 2684.7 of 20 000 requested, AFR csv rate-actual ≈ 0 (details.md P6).
- **P7 Silent. Budgets split the moved part off, with signs that differ per file.** GWF `WEL` −400 of −1000 (WEL-TO-MVR −600); MAW RATE 0; MOVER-FLOW −600; MVT-FLOW +600 (details.md P7).
- **P8 Silent. The MVR budget file has one record per package pair, mostly empty.** 90 records in 10 steps; `get_data(text="MOVER-FLOW")[-1]` reads 0; use `mvr_rates` (details.md P8).
- **P9 Silent. MVT/MVE need SFT/LKT/MWT/UZT (SFE/...) on BOTH ends; a WEL carries the cell value.** Without LKT 25 200.8 g/d vanished at 0.00 %; WEL 300 × C 2.0 = 600 (details.md P9).
- **P10 Silent. UZF provides only rejected infiltration (+ seepage); water it receives is rejected above vks·A.** (0.02 − 0.01)·10⁴ = 100 m³/d per cell; 200 delivered → 100 rejected (details.md P10).
- **P11 Loud. `mover=True` on every provider AND receiver.** "DOES NOT HAVE MOVER SPECIFIED IN OPTIONS BLOCK" (details.md P11).
- **P12 Loud. MVR pnames must match the name file; give every package an explicit pname.** flopy default `wel_0`: "Variable 'IMOVER' in 'GWF/WEL-1' cannot be assigned"; typo: "Mover capability not activated" (details.md P12).
- **P13 Loud. ids out of range.** "Provider ID = 2; Package size = 1", "Receiver ID = 31; package size = 19" (details.md P13).
- **P14 Loud. GWT/GWE coupled to a GWF with MVR need MVT/MVE.** "GWF water mover is active but the GWT MVT package has not been specified" (details.md P14).
- **P15 Loud. MVR needs ≥ 2 outer iterations.** outer_maximum 1: "Simulation convergence failure"; the template uses 500 (details.md P15).

## 3. Workflow

1. **Restate** in one block: the aquifer (gwf-builder) and each connected package (its skill), then
   every mover as `provider pname id → receiver pname id, TYPE value` with the id meaning (P5, P13),
   FACTOR vs rate (P1), the periods where it applies (P3), several movers per provider (P4), and
   for MVT/MVE the transport package of every advanced provider/receiver (P9). m and d.
2. **Size:** what each provider offers (pumped rate, drain discharge, (finf − vks)·A, outlet flow,
   reach outflow) against Qs; UZF receivers ≤ vks·A (P10).
3. **Copy the template** with the mode that fits (well, uzf, drn, lak, mvt, mve): explicit pnames
   (P12), `mover=True` (P11), `mvr_package` with 0-based ids, an empty list to stop movers (P3),
   MVR `print_flows` + budget file, OC printrecord BUDGET ALL, `outer_maximum=500` (P15).
4. **Check:** `python skills_v2/tools/check_all.py WS` (runs check_mvr with the MVT/MVE models; direct call
   `python skills_v2/mvr-builder/scripts/check_mvr.py WS [--gwt NAME] [--gwe NAME]`). It checks MOVER
   options, discrepancies, provided = TO-MVR and received = FROM-MVR per feature and step, every
   printed mover against its rule, reused WEL/DRN rows, and for MVT/MVE the APTs and Q × C. check_maw
   counts a MAW provider's RATE-TO-MVR as delivered (P7). [SKIP] lines name missing budget files.
5. **Read** with `skills_v2/tools/mf6_read.py` (also re-exported by `skills_v2/mvr-builder/tools_mvr.py`):
   `mvr_rates(ws, provider=None, receiver=None, time=None | t0=, t1=, kind="water"|"mass"|"energy")`
   → {(provider, id1, receiver, id2): value}, + = moved provider → receiver; `mvr_total(...)` sums
   it. Pumping = `budget_term(cbc, "WEL") + budget_term(cbc, "WEL-TO-MVR")` (P7); stream and lake
   results with `sfr_flow`, `lak_stage` (sfr-/lak-builder).
6. **Report:** each mover's rate per period (check_mvr prints the moved volumes), what stays on the
   provider's route (P2), the mover balance and discrepancies, MVT/MVE mass or energy moved, and
   which pitfalls were ruled out (P1, P3, P5).

## 4. Hand-offs

- Aquifer, WEL/DRN → gwf-builder; streams → sfr-builder; lakes → lak-builder; wells with a bore
  → maw-builder; unsaturated zone → uzf-builder; solute/heat in the aquifer → gwt-/gwe-builder.
- Not tested here: MVR between models (`modelnames`, GWF-GWF exchanges), MAW as a receiver, UZF
  seepage as a provider, RIV/GHB providers, MWT/UZT with MVT, DISV grids; say so.
