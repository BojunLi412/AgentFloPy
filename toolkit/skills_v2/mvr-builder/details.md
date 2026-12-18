# MVR builder: details

Evidence for every pitfall in SKILL.md §2 (same numbers), plus longer notes. Tested on
MF6 6.8.1 / flopy 3.11.0 unless marked mf6io rule.

**Test setup unless marked otherwise ("tested" = the template grid):** 1 layer, 11 × 21 cells of
100 m, top 20 m, bottom 0 m, K = 10 m/d (confined; Newton + convertible + STO in the uzf mode), CHD
west 12 m / east 10 m, a 19-reach SFR main stem along row 6 (rtp 10.5 m, INFLOW 5000 m³/d), two
stress periods of 10 d (5 steps each).

**Template:** `reference/mvr_template.py`, six modes, each passing `scripts/check_mvr.py` and the
exact balances in `scripts/selftest.py`:

| mode | movers | exact balance (selftest) |
|---|---|---|
| well | WEL (−1000) → SFR 1 FACTOR 0.6 / 0.3; MAW (−500) → SFR 10 FACTOR 1 | 600 / 300 and 500 m³/d; GWF `WEL` −400 / −700; MAW `RATE` 0 |
| uzf | 10 UZF cells (finf 0.02 > vks 0.01) → SFR FACTOR 1; WEL (−200) → 2 UZF cells FACTOR 0.4; SFR reach 19 → UZF UPTO 15 | 100 m³/d per cell = (finf − vks)·A, total 1000; 80 per irrigated cell; 15 diverted; 0 rejected |
| drn | DRN 1 → SFR EXCESS 50; DRN 2 → SFR THRESHOLD 50; p2 values 1e4 | Qa 92.509 → 42.509; Qa 59.427 → 50; p2 0 and 0 |
| lak | tributary SFR reach 4 → LAK FACTOR 1; LAK weir outlet → SFR UPTO 800 / 1e5 | 800 of 2669.72; p2 all 2672.07; reach 4 EXT-OUTFLOW/outflow < 1e-9 |
| mvt | lak + WEL (−300) → SFR; GWT with SFT, LKT, MVT | MVT-FLOW = Q × C_provider to 1e-12; WEL 300 × C_cell |
| mve | lak + GWE with SFE, LKE, MVE | MVE-FLOW = Q × ρw·cw × T_provider to 1e-9 |

Mover types (mf6io, confirmed by the drn/lak modes and P4; Qa = what the provider still has,
Qp = its total, Qs = VALUE):

| type | moved rate | tested |
|---|---|---|
| FACTOR | min(VALUE·Qp, Qa) | 0.6 × 1000 = 600 |
| EXCESS | Qa − Qs if Qa > Qs, else 0 | 92.509 − 50 = 42.509 (the 50 stays in DRN) |
| THRESHOLD | Qs if Qa ≥ Qs, else 0 | Qa 59.427 ≥ 50 → 50; Qa 59.4 < 1e4 → 0 |
| UPTO | min(Qa, Qs) | min(2669.72, 800) = 800 |

What a provider makes available (Qa): WEL/MAW the pumped rate actually extracted, DRN/RIV/GHB the
discharge from the aquifer, UZF rejected infiltration (+ groundwater seepage with
`simulate_gwseep`), SFR the reach outflow, LAK the outlet flow. Provider ids: WEL/DRN = list row of
the current period, MAW well, UZF cell, SFR reach, LAK OUTLET; receiver ids: SFR reach, LAK lake,
MAW well, UZF cell (mf6io rule). What is not moved stays on its normal route (leaves through the
WEL/DRN, flows downstream in SFR, leaves as EXT-OUTFLOW of the lake outlet).

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 FACTOR is a fraction; EXCESS, THRESHOLD and UPTO values are rates

Well mode, WEL −1000 → SFR reach 1: FACTOR 600 (a rate given as FACTOR) moved **1000** (all; GWF
`WEL` 0), FACTOR 1.5 also 1000: MF6 caps at the available rate with no message. UPTO 0.6 (a
fraction given as a rate) moved **0.6** m³/d (WEL −999.4), THRESHOLD 0.6 moved 0.6, EXCESS 0.6
moved 999.4; UPTO 600 moved 600. check_mvr FAILs FACTOR > 1 and WARNs for EXCESS/THRESHOLD/UPTO
values below 1 and for a mover that moves 0 in every step of a period.

### P2 Mover-type semantics: the part that is not moved stays on the provider's own route

DRN mode: EXCESS 50 on a drain discharging 92.509 m³/d moved 42.509 (the first 50 leaves through
the DRN); THRESHOLD 50 on 59.427 moved exactly 50 (9.427 leaves); in period 2 (values 1e4) both
moved 0 and all 151.90 m³/d left through the DRN. LAK mode: UPTO 800 on a weir outlet of 2669.72
m³/d moved 800; the other **1869.7** m³/d left the model as the outlet's EXT-OUTFLOW (external
outlet), it did not reach the stream. UPTO 1e5 moved all 2672.07 (EXT-OUTFLOW 1.8e-5). check_mvr
recomputes every printed mover from the rule (table "WATER MOVER PACKAGE (MVR) FLOW RATES": columns
AVAILABLE and PROVIDED; needs MVR `print_flows` and OC printrecord BUDGET ALL).

### P3 MVR period data persists; an omitted period reuses the previous movers

Well mode with movers only in period 1 (FACTOR 0.6): period 2 still moved **600** m³/d; the only
trace is "REUSING MVRS FROM LAST STRESS PERIOD" in the .lst. An explicit empty block (`perioddata={0: [...], 1: []}`, written as
`BEGIN period 2` / `END period 2`, "0 MOVERS READ FOR PERIOD 2") stopped it: 0 moved, WEL back to
−1000. flopy: `mvr.perioddata.set_data({0: [...]})` on an existing package keeps the old period-2
block (tested: 300 still moved in period 2 from the template's FACTOR 0.3); rebuild the package
instead. check_mvr prints which periods reuse movers.

### P4 Several movers from one provider run in input order

Each mover sees what the earlier ones left (the AVAILABLE column falls); FACTOR takes a fraction of
the provider TOTAL, capped at what is left; EXCESS/THRESHOLD/UPTO use what is left. Well mode,
WEL −1000, two movers: FACTOR 0.3 + FACTOR 0.3 → 300 + 300 (not 300 + 210); FACTOR 0.5 + 0.5 →
500 + 500; UPTO 600 + UPTO 600 → 600 + **400**; FACTOR 0.5 then THRESHOLD 600 → 500 + **0**
(500 left < 600); FACTOR 0.5 then EXCESS 200 → 500 + 300; UPTO 800 then FACTOR 0.5 → 800 + 200;
EXCESS 300 then FACTOR 0.5 → 700 + 300. To split a supply, use FACTOR fractions that sum to ≤ 1
(uzf mode: 0.4 + 0.4 of 200 = 80 + 80) or order the movers deliberately.

### P5 A WEL/DRN/RIV/GHB provider id is the ROW of the current period's list

Well mode, mover `WEL-1 1 → SFR-1 1 FACTOR 0.6` given in period 1 only; period 2 redefines the WEL
list with a new well (−200 m³/d at row 10, column 4) FIRST: the reused mover then moved **120**
m³/d from the new well and 0 from the intended one (which pumped its full −1000 out of the model);
the stream got 120 instead of 600, no message (mf6io: "the order of these boundaries may change by
stress period"). check_mvr FAILs when a reused mover's row is a different cell than in the period
the mover was defined.

### P6 A WEL provider moves only what it actually pumps

Injection well (+500 m³/d) as provider: moved 0 (GWF `WEL` +500); check_mvr WARNs (moves 0 in every
step, available 0) for a WEL or MAW provider; a UZF/SFR/LAK/DRN provider with nothing available (no
rejected infiltration, no outflow) is a hydrologic state and gets one INFO line instead. With `auto_flow_reduce=0.1` in a Newton unconfined model (uzf mode, WEL −20 000
requested at row 3, column 16, FACTOR 1 → SFR): moved 17 842 m³/d in step 1, 2684.7 at the end,
equal to the reduced pumping. The AFR csv then reports `rate-actual` ≈ 0 (−1.7e-9) because the
moved part is booked separately (P7); the pumped rate is WEL + WEL-TO-MVR.

### P7 Budgets split the moved part off, with opposite signs per file

| where | term | value (well mode, t = 10 d) |
|---|---|---|
| GWF budget (.cbc/.lst) | `WEL` | −400 (the part that leaves the model, NOT −1000) |
| GWF budget | `WEL-TO-MVR` | −600 (DRN: `DRN-TO-MVR`; UZF seepage: `UZF-GWD-TO-MVR`) |
| MAW budget file | `RATE` / `RATE-TO-MVR` | 0 / −500 (also `CONSTANT-TO-MVR`, `FW-RATE-TO-MVR`) |
| UZF budget file | `REJ-INF` / `REJ-INF-TO-MVR` | 0 / −100 per cell |
| SFR/LAK budget file | `TO-MVR` / `FROM-MVR` | − provider / + receiver (+600 at SFR reach 1) |
| MVR budget file | `MOVER-FLOW` q | **−600** (node = provider id, node2 = receiver id) |
| MVT / MVE budget file | `MVT-FLOW` / `MVE-FLOW` q | **+600** mass/d (300 × C 2.0), + energy |
| .lst WATER MOVER BUDGET | IN / OUT | IN = provided (WEL-1 600), OUT = received (SFR-1 600) |
| GWT .lst MASS table | `WEL-TO-MVR` (SSM_WEL-1) | OUT 600 |

Pumping read from `budget_term(cbc, "WEL")` is therefore short by the moved part. maw-builder
`check_maw.py` used to read only `RATE` and FAILed a MAW provider ("rate delivered ... 0.000 of
−500.000", "per-connection inflows sum to the well discharge ... 1") although the well pumps 500, all
of it to the mover; it now counts `RATE-TO-MVR` (and the other MVR terms) as delivered water.

### P8 Reading the moved rates from the MVR budget file

The MVR budget file holds one `MOVER-FLOW` record per provider × receiver PACKAGE pair per time
step, most of them empty: with WEL, MAW and SFR, 9 records per step, 90 in 10 steps.
`cbc.get_data(text="MOVER-FLOW")[-1]` is the last pair (SFR-1 → SFR-1), empty, so it reads 0 moved;
`paknam` is the provider, `paknam2` the receiver, `node`/`node2` their ids, q < 0. Use
`tools_mvr.mvr_rates(ws, provider=..., receiver=...)` (positive, per mover, rate / series / volume
over [t0, t1]) or the MVR `budgetcsv_filerecord`.

### P9 MVT/MVE need the advanced transport package on BOTH ends; a WEL carries the cell value

MVT mode without LKT (lake has no transport package): Normal termination, GWT budget 0.00 %; the
tributary SFT sent **25 200.8** g/d TO-MVR, the MVT table moved 0.00 of it (it vanished), and the
lake outlet carried the aquifer-cell concentration 0.0087 instead of the lake's 7.51 (23.2 vs
20 073 g/d). MVE mode without SFE (the receiving stream): Normal termination, LKE TO-MVR 1.11e11
J/d, MVE moved 0. check_mvr FAILs both (missing APT, MVT/MVE-FLOW ≠ Q × C, APT TO-MVR ≠ sum of
flows). A standard provider (WEL, DRN) has no transport package: it hands on the transport CELL
concentration (tested WEL −300 in a cell at C = 2.0: 600 g/d exactly, booked in the GWT table as
`WEL-TO-MVR`, SSM_WEL-1). MVT-FLOW = Q × C_provider held to 1e-12 relative in the template;
MVE-FLOW = Q × ρw·cw × T (ρw·cw = 4.184e6 J/m³/°C from EST).

### P10 UZF: it provides only rejected infiltration (and seepage); what it receives can be rejected

uzf mode: a cell with finf 0.02 and vks 0.01 m/d on 100 × 100 m provides (0.02 − 0.01)·10⁴ =
**100** m³/d (REJ-INF-TO-MVR), not the infiltration. Groundwater seepage is offered only with
`simulate_gwseep` (GWF `UZF-GWD-TO-MVR`). Water delivered TO a UZF cell is added to its infiltration
and limited by vks: 200 m³/d delivered to a cell with vks·A = 100 → **100** rejected (REJ-INF,
leaves the model unless that cell is also a provider); the template delivers 80 and rejects 0.

## Loud pitfalls (MF6 stops with an error; the check script prints the ERROR REPORT)

### P11 `mover` missing on a provider or receiver

`mover=True` missing on the WEL: "MODEL AND PACKAGE "GWF/WEL-1" DOES NOT HAVE MOVER SPECIFIED IN
OPTIONS BLOCK" (same for the SFR receiver). A package with `mover=True` that no mover uses is
harmless (tested MAW −500 pumped normally, RATE −500).

### P12 pname mismatch between MVR and the name file

A WEL built without `pname` is `wel_0` in flopy's name file; MVR entries for "WEL-1": "Programming
error in memory manager. Variable 'IMOVER' in 'GWF/WEL-1' cannot be assigned because it does not
exist in memory manager." A typo ("WEL-2"): "Mover capability not activated in GWF/WEL-2 ... Add
"MOVER" keyword to package options block" (misleading: the name is wrong, not the option). Case does
not matter ("wel-1" worked). check_mvr lists the pnames it found.

### P13 ids out of range (flopy ids are 0-based)

Provider row 2 of a 1-well WEL: "Provider ID < 1 or greater than package size / Provider ID = 2;
Package size = 1"; reach 31 of 19: "Receiver ID < 1 or greater than package size / Receiver ID = 31;
package size = 19". flopy adds 1 to id1/id2. A LAK provider id is an OUTLET (lak-builder P20).

### P14 GWT/GWE without MVT/MVE while GWF has MVR

"GWF water mover is active but the GWT MVT package has not been specified. activate GWT MVT
package." The GWE message is the same text (it says GWT MVT); the GWE .lst also labels the MVE flow
table "(MVT)".

### P15 MVR needs at least two outer iterations per time step

IMS `outer_maximum=1`: "Simulation convergence failure" (the .lst says "MOVER PACKAGE REQUIRES AT
LEAST TWO OUTER ITERATIONS. CONVERGE FLAG HAS BEEN RESET TO FALSE"). The template uses 500 (LAK,
lak-builder P16).

Always call `run_simulation(silent=True, report=True)` and show the buffer tail on failure.

## Notes

### Checks (`scripts/check_mvr.py`, run by `tools/check_all.py`)

```bash
python skills_v2/tools/check_all.py WS                      # all checks, default options
python skills_v2/mvr-builder/scripts/check_mvr.py WS        # GWF + MVR
python skills_v2/mvr-builder/scripts/check_mvr.py WS --gwt gwt   # + MVT
python skills_v2/mvr-builder/scripts/check_mvr.py WS --gwe gwe   # + MVE
python skills_v2/mvr-builder/scripts/selftest.py            # after changing the template, flopy or MF6 (~35 s)
python skills_v2/mvr-builder/tools_mvr.py --test            # the readers (~3 s)
```

The balance checks read binary budget files (double precision): provided = TO-MVR and received =
FROM-MVR hold to 0 in the template (tolerance 1e-6 × the largest mover rate). The rule check reads
the printed table (4 significant digits, tolerance 2e-3). An SFR provider with FACTOR 1 leaves
~2e-6 m³/d (1e-9 of its outflow) on its own route: solver tolerance, not a leak.

### Negative controls in the selftest (must FAIL check_mvr)

FACTOR 600 (P1), WEL list reordered with a reused mover (P5), MVT without LKT (P9), MVE without SFE
(P9).

### Not tested

MVR between models (`modelnames`, GWF-GWF exchange MVR), MAW as a receiver (mf6io rule:
receiver id = well), UZF seepage (`simulate_gwseep`) as provider, RIV/GHB
providers, MWT/UZT/MWE/UZE with MVT/MVE, DISV/DISU grids.
