# Props builder: details

Evidence for every pitfall in SKILL.md §2. Every number below was produced on MF6 6.8.1 /
flopy 3.11.0 (Python 3.12) by a run; "template" means `reference/props_template.py`, "selftest"
`scripts/selftest.py`. Units: m and d.

The template has five modes, each built with its twin(s) in `WS/twin_*` and passing
`scripts/check_props.py`: tvk (vs twin_base and twin_zone: 0.0 / 4.2e-10 / 4.1e-10 m), tvs (vs
twin_restart: 4.5e-10 m every step), arrays (RCHA + EVTA vs list RCH + EVT: heads and budgets 0.0),
grid (CHDG/RIVG/WELG/GHBG/DRNG vs lists: heads 0.0, budgets ≤ 5.7e-14 m³/d), obs (every csv value
= the head/budget file within 3.6e-15; = `value_at` / `budget_term` of mf6_read).

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 TVK values persist; only the listed cells change

TVK replaces K of the listed cells from the START of the period where its block appears and keeps
it in every later period, also through an EMPTY block (flopy `{2: []}`); cells not listed keep their
NPF K. Tested (2 layers × 11 × 21, K = 10 → 0.5 in a 5-column zone at period 2, 3 steady periods):
period 3 with no block or an empty block = the zone twin to 2.3e-10 m, and differs from the base
by 0.718 m; relisting K = 10 in period 3 restored the base (3.2e-10 m). Template: period 3 (empty
block) = twin_zone, 4.1e-10 m. To end a change, list the original values again. (Contrast: an
empty MVR block stops the movers; an empty TVK block changes nothing.) Detect: check_props
recomputes FLOW-JA-FACE with NPF + TVK (persisting) every step (`TVK period 3 (empty TVK block:
earlier TVK values persist)`).

### P2 TVK `k` changes K only: k22 (if given in NPF) and k33 keep their start values

Also when k33 was omitted in NPF (defaulted from k) and when K33OVERK/K22OVERK gives them as
ratios: the ratio is applied to the start K once and not re-applied. An OMITTED k22 is different: MF6
then uses K itself for the y direction, so it follows the TVK `k`. Tested on MF6 6.8.1: a 5 x 1 column
(flow along the column, CHD 10 and 0 m, K 10, TVK `k` 0.1 in the middle cell in period 2): flow 250 →
9.709 m3/d with k22 omitted, 250 → 250 with k22 = 10 given; bench HSP06 (k33 given, k22 omitted, TVK `k` +
`k33` on 444 cells): y-direction FLOW-JA-FACE matched k22 = new k on all 29 028 connections and was up to
52 254 m3/d off with k22 = start value. Tested:
- k33 = 1.0 given, zone k 10 → 0.5 by TVK `k` only: vs a twin with k and k33 lowered: 0.287 m
  (head at (1,6,11) 12.672 vs 12.835).
- flow along columns (K22 direction), k22 = k33 = k given: TVK `k` only = twin "k only" (3.6e-10),
  vs twin with all three lowered 0.454 m. k22/k33 omitted (defaults = k): 0.110 m off the twin
  where all three follow k.
- K33OVERK (ratio 0.1): TVK `k` only = twin with K33 = 1.0 absolute (2.4e-10 m), not ratio × new K
  (0.287 m off); TVK `k` + `k33 0.1` (a ratio, because of K33OVERK) = the ratio twin (5.3e-10 m).
- template demo (selftest): `k` only vs twin_zone (k, k22, k33 lowered): 0.523 m.
List `k`, `k22`, `k33` for an isotropic change. check_props WARNs on cells where TVK sets k without
k33 (and without k22 when NPF gives k22): it cannot know the intent.

### P3 TVS acts only in periods where STO has its own PERIOD block

MF6 6.8.1 reads a TVS PERIOD block only when STO also has a PERIOD block for that period. Tested
(1 layer 21 × 21, Δx 50 m, confined, well −500 m³/d, CHD perimeter, 2 × 5 d, ss 1e-3 → 2e-4 at
period 2): with STO `transient={0: True}` (one block) the ss inferred from STO-SS stayed 1.0e-3 in
every period-2 step, the .lst printed 0 "TVS package" lines (PRINT_INPUT on), and the well-cell
head ended at 16.977 m vs 16.829 m for the equivalent restart (max 0.194 m off); with
`transient={0: True, 1: True}` 441 lines and the restart twin to 4.5e-10 m. Three periods, TVS in
period 3: STO blocks in periods 1, 2 → ignored; 1, 3 → applied; 1 → ignored. No error, no warning.
Detect: check_props FAILs a TVS period without its STO block ("has no STO PERIOD block") and any
step whose STO-SS ≠ ss·V·Δh/Δt with the intended ss (selftest xfail_tvs_no_sto_block).

### P4 TVS storage-change integration (the default) makes heads jump

Without DISABLE_STORAGE_CHANGE_INTEGRATION, MF6 conserves the stored volume when ss/sy change:
Ss·V·h with h measured from ELEVATION 0 (datum dependent) and Sy·A·(h − bot). Tested (P3 setup, ss
1e-3 → 2e-4): well-cell head at step 1 of period 2: 82.89 m (bottom at 0), 424.73 m above the
bottom when the whole model is shifted up 100 m, −88.03 m below it when shifted down 50 m; with the
option 17.09 m in all three = the restart twin (4.5e-10 m). End of period 2: 19.14 vs 16.83 m.
Sy 0.2 → 0.1 (unconfined, water table 7.65 m, top 10): step-1 head 66.03 vs 7.62 m (independent of
the datum). PERCENT DISCREPANCY stays 0.0: the budget cannot see it. For "the aquifer now has a
different ss/sy" (equivalent to an STO change), set the option. Detect: check_props compares STO-SS
of the first step after the change with ss·V·Δh/Δt (xfail_tvs_integration: 799.8 of 717 m³/d);
`--allow-integration` only if the jump is meant.

### P5 ss vs sy; TVS in steady periods

In water-table (convertible, partly saturated) cells storage is Sy: ss 1e-3 → 1e-5 there changed
heads by at most 0.0022 m vs 0.0439 m for sy 0.2 → 0.1 (P3 setup, unconfined, option on). In
steady-state periods storage is off: a model with only steady periods gave 0.0 m difference with TVS.
TVS values set in a steady period persist into later transient periods (if those have STO blocks,
P3). check_props WARNs for a TVS block in a steady period and for a model without transient periods.

### P6 RCHA on inactive top cells is dropped, FIXED_CELL or not

READASARRAYS applies recharge to layer `irch` (default 1) of each column. Where that cell has
idomain 0 or −1 the recharge vanishes; it is NOT moved to the active cell below (the "reassign
below" rule is for list RCH cells that go dry, P7). Tested (2 layers × 10 × 15, Δx 100 m, layer 1
inactive in columns 1–5): 480 of 980 m³/d applied (500 lost = 51 %), with or without FIXED_CELL,
idomain 0 and −1 alike; `irch` = layer 2 in those columns: 980 of 980. List RCH on those cells stops
MF6 instead (P23). Template: irch from the highest active layer; xfail_rcha_no_irch: 680 of 980
(300 lost). Detect: check_props compares the RCH/RCHA budget with Σ rate·area ("recharge applied").
Not a loss, and reported as INFO: columns with no active cell at all (outside the model: bench HSP05, an LGR
parent's 80 cells under the child, which has its own RCH) and lake columns whose lake gets LAK RAINFALL
(recipes P3: bench MPK08).

### P7 Dry top cells: recharge goes down unless FIXED_CELL

Unconfined, water table (8 m) below the layer-1 bottom (10 m), all 150 layer-1 cells dry: RCHA and
list RCH applied 980 of 980 m³/d to layer 2 by default; with FIXED_CELL 0 of 980 (all lost, Normal
termination). Detect: the same recharge balance (P6).

### P8 flopy `irch` / `ievt` are 0-based

flopy adds 1 when it writes them: `irch=1` became "2" in the file and put recharge on nodes 151–300
(layer 2) of a 2-layer 10 × 15 grid. Pass the 0-based layer (0 = top layer). An out-of-range layer
stops MF6.

### P9 flopy's silent defaults for RCHA and EVTA

`ModflowGwfrcha(gwf)` without `recharge` writes CONSTANT 0.001 m/d: 1400 m³/d applied in the P6 grid
where none was meant. `ModflowGwfevta` without arrays writes surface 0.0, rate 0.001, depth 1.0:
with heads 9–15 m above that surface, ET ran at its maximum rate in every cell, −3.900 vs −2.261
m³/d intended (+73 %), midpoint head 11.000 vs 11.378 m (1D, 41 × 10 m cells, CHD 15/9, intended
surface 12, depth 2, rate 1e-3). check_props WARNs on exactly these default values. Pass every array.

### P10 EVTA: surface is an elevation, depth a positive length, linear only

ET = rate·A·clip((h − (surface − depth))/depth, 0, 1); tested exact to 1.4e-16 m³/d, and EVTA = list
EVT (0.0). Surface typed as a depth below land (2 instead of the elevation 12): full rate everywhere,
−3.900 vs −2.261 m³/d. A negative depth (−2) runs with no message: −1.700 m³/d. EVTA has no
segments: list EVT with NSEG 3 (PXDP 0.2, 0.5; PETM 0.5, 0.2) gave −2.025 vs −2.261 linear; use list
EVT for a curve. Detect: check_props recomputes every cell's ET, FAILs depth ≤ 0
(xfail_evt_negdepth), WARNs when every cell is at the maximum rate.

### P11 Grid packages: only 3.0e30 means "no boundary"

CHDG/WELG/RIVG/GHBG/DRNG read a value for EVERY cell; DNODATA = 3.0e30 marks the cells without a
boundary (flopy default). Tested (CHDG, 2 × 12 × 20 = 480 cells, 48 meant): fill 0 → all 480 cells
CHD, heads 0–16 m; −999 → 480 CHD cells at −999 m; 1e30 → 480 CHD cells at 1e30 (head file values
that readers treat as dry); NaN → crash (P26). Detect: check_props FAILs a stand-in value (0, −1,
−999, −9999, 1e30, ...) filling ≥ 50 % of the active cells (xfail_chdg_fill0: head 0 in 432 of 480)
and any |value| ≥ 1e29 other than 3.0e30; `--allow-dense` if every cell is meant.

### P12 Grid packages: the first array decides; 3.0e30 in the others is used as a value

The FIRST array (CHDG head, WELG q, RIVG stage, GHBG bhead, DRNG elev) decides which cells are
boundaries; other arrays left at 3.0e30 at those cells are used as numbers. Tested (1 × 3 × 5, CHD
16 m on the west column, river cell at the east end, K 5 m/d):
- cond left at 3.0e30 (stage 14, rbot 13): the cell is pinned at 14.000 m, RIV flow printed 0,
  PERCENT DISCREPANCY 200 %, Normal termination (also next to a complete river cell).
- stage left at 3.0e30 (cond, rbot set) next to a complete river cell: the cell is silently dropped
  (template xfail_rivg_no_stage: 11 of 12 river cells, RIV 168.365 vs 166.804 m³/d).
- stage 3.0e30 in EVERY cell: MF6 6.8.1 then takes the cells from the next array with data (cond)
  and uses stage 0: a river at 0 m drained 637.7 m³/d, cell head 6.38 vs 14.80 m (with rbot 13 it
  stops: stage 0 < rbot). Only rbot set: also a boundary (q 0).
Set every array of a boundary cell, or none. Detect: check_props FAILs partial cells ("some arrays
at 3.0e30") and WARNs when the first array is empty; `grid_cells` returns the cells MF6 uses.

### P13 OBS writes every time step, independent of OC

MF6 OBS has only CONTINUOUS output: one csv row per time step. Tested: OC saving LAST → 9 obs rows vs
2 head records. Compare obs with binary output at the common times only (check_props, `obs_vs_output`).

### P14 Recharge and ET on CHD cells are booked as 0

The CHD absorbs it. Tested: 10 CHD cells × 4e-4 m/d × 10⁴ m² = 40 of 1020 m³/d did not appear in the
RCHA budget (980); template tvk: 17.5 of 157.5 m³/d. check_props reports it and excludes it from
the balance.

### P15 OBS cellids: flopy 0-based, written 1-based

flopy writes (0, 10, 10) as "1 11 11". Typing the 1-based numbers in flopy reads another cell:
(1, 5, 10) in a 2-layer model read layer 2, row 6, column 11: 12.613 vs 12.886 m intended (−0.273 m),
no message; in a 1-layer model it stops (P27).

### P16 OBS `head` is the head of the cell, not of a point

Tested: head obs = the head file to 3.6e-15 m; `value_at` 5 m from the well-cell centre differs by
0.178 m (17.540 vs 17.718). For a piezometer between cell centres use `value_at`; for the well bore,
maw-builder.

### P17 `drawdown` obs = strt − h (IC), not relative to an earlier period

Tested (steady period 1, then pumping; strt 0.5 m above the steady solution): drawdown 0.480 m at
the end of the steady period; at the end 2.540 m vs 2.060 m from pumping alone (+23 %). Set IC strt
to the pre-pumping heads (a steady run) or difference the heads yourself (`drawdown_at`).

### P18 Signs: flow-ja-face(ID, ID2) > 0 = into ID; package obs > 0 = into the aquifer

Tested (21 × 21, flow west → east): flow-ja-face((1,11,6), (1,11,7)) = −16.46 m³/d, the reverse
+16.46, equal to FLOW-JA-FACE of the budget file at n's connection to m. Template obs mode (selftest):
wel obs −300 (pumping), chd obs +10.85 (into the aquifer), riv obs +18.71 (river → aquifer), each =
`budget_term(cbc, ..., node=)`; flow-ja-face(5,6) = −16.27 = −flow-ja-face(6,5).

### P19 Grid input writes every cell: it pays only for dense boundaries

Same answer as lists (heads 0.0, budgets ≤ 5.7e-14 m³/d). Files for 48 CHD cells of 480: chdg 8071 vs
chd 1327 bytes; 12 river cells: rivg 23 796 vs 838 bytes. 300 × 300 = 90 000 cells, DRN on 100 % of
them: DRNG 3.1 MB vs list 3.7 MB; 10 %: 2.9 vs 0.4 MB; 1 %: 2.9 vs 0.04 MB; flopy write 0.5 vs
0.2–0.7 s, MF6 run 0.6–0.9 s either way. Use grid input for raster-like boundaries covering most of
the grid, lists for a few cells; RCHA with a CONSTANT is one line.

### P20 OBS DIGITS truncates

Default: full precision (Fortran g0, ~16 significant digits, e.g. 19.60000000011590), not 6. DIGITS 4
wrote 19.60: head error 0.0048 m, flow-ja-face 0.0048 m³/d, drawdown 3.5e-4 m. Detect: check_props
FAILs obs that differ from the binary output by more than 1e-6 relative (xfail_obs_digits4: worst
0.00482 of 16.27) and WARNs on DIGITS < 10.

### P21 OBS on a cell without that boundary writes 3.0e30, no error

Tested: riv obs on a non-river cell → 3.0e30 every row; rch obs on a layer-2 cell under RCHA → 3.0e30;
a well absent in period 1 (`{0: []}`) → 3.0e30 in that period's row only (template obs mode: WARN).
Detect: check_props FAILs an obs that is 3.0e30 at every time (xfail_obs_no_boundary), WARNs when
only some rows are, and compares only the other rows.

## Loud pitfalls (MF6 stops)

### P22 TVK K ≤ 0

"TVK changed hydraulic property K is <= 0 for cell (1,1,9)  0.00000".

### P23 List RCH on an idomain ≤ 0 cell

"Cell is outside active grid domain: (1,10,1)" (50 errors for 5 inactive columns). RCHA drops the
same recharge silently (P6).

### P24 Grid MAXBOUND smaller than the number of boundary cells

CHDG with MAXBOUND 10 for 48 cells: "Cell is already a constant head ((1,1,1))" (the message does not
name MAXBOUND). MAXBOUND 48, 60 or omitted: fine.

### P25 RCHA / EVTA budget terms are named RCHA / EVTA

`budget_term(cbc, "RCH")` → KeyError "no 'RCH' record ... records: ['CHD', 'FLOW-JA-FACE', 'RCHA']";
.lst: "term 'RCH' not in the VOLUME table ... terms: ['CHD (CHD_0)', 'RCHA (RCH-1)']". Use "RCHA" /
"EVTA". CHDG/WELG/RIVG/GHBG/DRNG keep CHD/WEL/RIV/GHB/DRN. flopy `get_data(text="RCH")` matches RCHA
by substring.

### P26 NaN in a grid array; RIVG rbot left at 3.0e30

NaN: "forrtl: error (65): floating invalid" (no ERROR REPORT, empty budget file). rbot 3.0e30 with
stage 14: "RIVER STAGE (14.0000) IS LESS THAN RIVER BOTTOM".

### P27 OBS 1-based cellid in a 1-layer model

(1, 11, 11) typed in flopy → "Layer number in list (2) is outside of the grid ... Error occurred while
reading file 'gwf.obs'". In multi-layer models the same mistake is silent (P15).

## Notes

### Input format (flopy 3.11)

- TVK: `ModflowUtltvk(npf, perioddata={kper: [[(l, r, c), "k"|"k22"|"k33", value], ...]})`; TVS:
  `ModflowUtltvs(sto, disable_storage_change_integration=True, perioddata={kper: [[cell, "ss"|"sy",
  value]]})`. flopy writes `TVK6 FILEIN` / `TVS6 FILEIN` into the NPF / STO options. A time series
  (TS6) gives gradual changes inside a period (not tested here).
- RCHA / EVTA: `ModflowGwfrcha(recharge=array (nrow, ncol), irch=0-based layers)`,
  `ModflowGwfevta(surface=, rate=, depth=, ievt=)`; options READASARRAYS (flopy sets it). Name file:
  RCH6 / EVT6.
- Grid packages: `ModflowGwfchdg(head=)`, `welg(q=)`, `rivg(stage=, cond=, rbot=)`, `ghbg(bhead=,
  cond=)`, `drng(elev=, cond=)`, each an (nlay, nrow, ncol) array or {kper: array}; option
  READARRAYGRID; name file CHD6 / WEL6 / ... (not CHDG6); budget text CHD / WEL / ...
- OBS: model `ModflowUtlobs(gwf, continuous={csv: [(name, "head"|"drawdown"|"flow-ja-face", cell
  [, cell2])]})`; package `pkg.obs.initialize(filename=, continuous={csv: [(name, "chd"|"wel"|"riv"|
  "ghb"|"drn"|"rch"|"evt", cell)]})`. Names come back UPPER-CASE in the csv (`read_obs` is
  case-insensitive). Obs work on grid packages by cellid (boundnames are list-only).

### check_props.py

`python skills_v2/props-builder/scripts/check_props.py WS [--gwf gwf] [--tol 1] [--rtol 1e-6]
[--allow-dense] [--allow-integration]` (DIS only). Its docstring lists the checks. The TVK flow check
recomputes the harmonic DIS conductance (horizontal T = K·thickness for confined or fully saturated
cells, vertical A/(Δz₁/2K33₁ + Δz₂/2K33₂)); it is skipped with XT3D, ALTERNATIVE_CELL_AVERAGING or
angles. The TVS check needs HEAD and BUDGET saved every step.
