# MAW builder: details

Evidence for every pitfall in SKILL.md §2 (same numbers), plus longer notes. All tested on
MF6 6.8.1 / flopy 3.11.0.

**Test setup behind the numbers below unless stated:** 41 × 41 graded grid (10 m core cells,
growing ×1.3 to ~2.3 km), CHD perimeter at 20 m, one confined layer 0-10 m, K = 10 m/d
(T = 100 m²/d), well in the central cell, r_w = 0.1 m, Q = −500 m³/d, steady.

**Template:** `reference/maw_template.py`, four modes (thiem, multilayer, headlimit, transient;
thiem also with `--condeqn CUMULATIVE`), each passing `scripts/check_maw.py`, against Thiem
(+ skin) or Theis at the well radius where one exists. `scripts/selftest.py` runs them all.

**Units:** m and DAYS. K and `hk_skin` in m/d (m/s × 86400), `rate` in m³/d (**negative =
pumping**), `radius` in m and it is the **radius** (a "20 cm well" is 0.1 m), conductance
(SPECIFIED, `fwcond`) in m²/d. TDIS `time_units` is only a label.

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 The well-bore head is not in `gwf.hds`

The GWF head file holds the cell head, i.e. the Thiem head at r_eq ≈ 0.20·Δx. The bore head
is in the MAW `head_filerecord` file (read with `maw_head(ws, well)`, or
`HeadFile(..., text="HEAD")`) and the `head` observation (both identical). Tested: cell head
14.4261 m, bore head 12.0443 m (drawdown 5.57 vs 7.96 m, the cell understates it by 30 %);
Thiem from h(50 m) to r_w: 12.0448 m. The implied r_eq was 1.994 m = 0.199·Δx (flopy's
`dev_peaceman_effective_radius` is an unsupported dev option).

Alternative for a single-layer well: WEL + Thiem correction
h_w = h_cell − |Q|/(2πT)·ln(r_eq/r_w), r_eq ≈ 0.20·Δx: tested 12.0446 vs MAW 12.0443 m.

### P2 `condeqn` choice

Tested, same well, `hk_skin` = 2 m/d, `radius_skin` = 0.5 m:

| condeqn | h_w (m) | note |
|---|---|---|
| THIEM | 12.0443 | Thiem 12.0448 |
| CUMULATIVE | 6.9213 | Thiem + skin loss \|Q\|/(2πb)(1/K_s − 1/K)·ln(r_s/r_w) → 6.9218 |
| **SKIN** | **9.3031** | its conductance (97.60 m²/d = 2πb/[(1/K_s − 1/K)·ln(r_s/r_w)]) is the skin loss only, the cell-to-bore Thiem loss is dropped |
| MEAN | 9.1210 | C = 94.25, its own formula; it did not reduce to THIEM even with hk_skin = K: 13.3651 |
| SPECIFIED, 50 m²/d | 4.4261 | h_w = h_cell − 500/50 exactly |

Use THIEM (no skin), CUMULATIVE (skin), MEAN (partial screens), SPECIFIED (measured loss).
Because SKIN drops the formation loss, its bore head follows the cell head and the grid: bench3 HPK02
(SKIN, max rate for a bore-head limit) gave 73.2 / 66.8 / 61.6 L/s for 5 / 2.5 / 1.25 m cells, CUMULATIVE
58.1 / 58.0 / 58.0 (key 56.2). check_maw WARNs SKIN when the cell's r_eq (0.14·√(Δx²+Δy²)) > 1.5·r_skin.
CUMULATIVE with hk_skin > K (an improved well) runs: 12.6847.

### P3 Radius vs cell size, and radius vs diameter

The Thiem conductance uses ln(r_eq/r_w), so r_w must be well below 0.2·Δx. Tested (Δx = 10 m):
r_w = 1.0 → h_w = 13.8767; r_w = 1.9 → C = 12 916 m²/d, h_w = 14.3874 ≈ cell head 14.4261 (the
well loss vanishes, no warning); r_w ≥ 2.0 is loud (P15). Diameter passed as radius (0.2
instead of 0.1): h_w = 12.5959, drawdown 7.40 vs 7.96 m (−7 %). Refine the grid if r_w is not
≪ Δx.

### P4 THIEM, SKIN and CUMULATIVE ignore `scrn_top`/`scrn_bot`

They are reset to the cell top/bottom; the .lst STATIC WELL CONNECTION DATA table shows it.
THIEM also ignores `hk_skin`/`radius_skin`. Tested: THIEM with the screen at 5-10 m of a 0-10 m
cell, or with hk_skin = 0.001, gave the full-cell result 12.0443. MEAN honours the screen: half
screen → C 94.25 → 47.12, h_w 9.12 → 3.82; a MEAN screen extending beyond the cell is clipped
to it (tested 50 to −20 m: same as the full cell). For a partial screen use MEAN with
scrn_top/scrn_bot, or split the layer so the screen fills whole cells + THIEM.

### P5 MAW splits Q by conductance × (h_cell − h_w), not by T

With equal cell heads the split equals the K·b fractions (tested K = 10/1/20 m/d, three 10 m
layers: 161.29 / 16.13 / 322.58 m³/d, exact). With an aquitard between the screens and an
ambient downward gradient (template `multilayer`: K 10 / 0.001 / 20, far-field heads 40/38/36
m): MAW took 219.61 / 280.39 m³/d (44 / 56 %) where a WEL split by T gives 166.7 / 333.3
(33 / 67 %). Do not hand-split a multi-layer well over WEL cells.

### P6 An idle MAW (rate 0) is a conduit between aquifers

Tested (same setup, period 1): 52.95 m³/d enters the well from layer 1 and leaves into layer 3;
bore head 37.33 m. A WEL with q = 0 moves nothing. Model abandoned wells as MAW if cross-flow
matters.

### P7 Rate reductions are silent

Tested (unconfined, 10 m saturated, K = 10, requested −600 m³/d, more than it can give):
- `rate_scaling` (pump 1 m, length 1 m) + NEWTON delivered −350.82 (bore head 1.557 m);
- `head_limit 2.0` delivered −301.30 at h_w = 2.000;
- `head_limit 2.0` + `shut_off 350 400` (steady) delivered **0** with h_w = strt, while the
  budget %-discrepancy went to 199 % of a ~1e-5 m³/d total;
- in a 5-step transient run (10 d) the same shut_off never tripped; head_limit alone cut the
  rate from −517.6 to −432.5.

Nothing in mfsim.lst says so: compare the RATE term with the request (check 5 of
`check_maw.py`; `maw_flows(ws, well)["rate"]` is the delivered rate), or write
`mfrcsv_filerecord` (rows: rate-requested, rate-actual). (flopy's docstring says SHUT_OFF
applies to "injection wells (RATE < 0)"; it acted on this extraction well.) `head_limit` is
the legacy MNW2-style option (no NEWTON); `shut_off` can switch the well off completely.

### P8 A dry connected cell carries nothing; the rest of the screen takes the rate

Tested (two unconfined layers 10-20 / 0-10 m, water table 12 m, NEWTON): Q = −100 → layer 1
9.68, layer 2 90.32 m³/d; Q = −300 → layer 1 0.00, layer 2 300.00 (layer-1 well cell at 8.83 m,
below its bottom; without NEWTON it is HDRY −1e30), Normal termination. `flow_correction` only
matters when the bore head is below a screen bottom while the cell is wet: Q = −150 → layer-1
inflow 8.17 → 6.63; Q = −200 → 1.13 → 0.08 m³/d.

### P9 A flowing well needs the `flowing_wells=True` option

Without it the `flowing_well` period entry is accepted and ignored. Tested (artesian head 20 m,
fwelev 15 m, fwcond 1000 m²/d, fwrlen 1 m): no option → 0 m³/d, bore head 20.000; with it →
281.29 m³/d (FW-RATE), bore head 15.524. Inside fwrlen the conductance is reduced (effective
536 of 1000 m²/d here); fwcond 10 → exactly 10·(h_w − 15) = 43.14 m³/d. The discharge is the
FW-RATE term / `fw-rate` observation (`maw_flows(...)["fw_rate"]`), not RATE. Set rate 0 and IMS
MODERATE (P18).

### P10 `strt` of the well and well-bore storage only matter in transient runs

Steady: strt 0.5 or 20 m gave the same 12.0443. Transient, first step (Δt = 0.0011 d), strt 20
(ambient) vs 0.5: aquifer→well 397 vs 823 m³/d; with r_w = 1 m: 30 vs 3216 m³/d; all converge
by 1 d. Use the ambient head as strt. Well storage delays early bore drawdown vs Theis at r_w
(T = 100, S = 1e-4): −29 % at t = 0.00085 d, −1.3 % at 0.0084 d, < 0.4 % from 0.027 d
(`no_well_storage`: −5.2 %, −0.5 %, grid error). Compare with Theis only after that (template:
`--tmin 0.02`, NRMSE 0.13 %).

### P11 MAW in a GWT model needs MWT (or at least an SSM entry)

Tested (injection +100 m³/d at C = 1 for 10 d, 1000 g expected): no MWT and no SSM source →
0.00 g in the aquifer (SSM_MAW-1 = 0, no warning); SSM `("MAW-1","AUX","CONCENTRATION")` →
999.95 g; MWT → 999.95 g. Cross-flow (P6 well, rate 0, layer 1 at C = 1): SSM carried 0.03 g
into layer 3 in 10 d, MWT 510.65 g (≈ 529 expected). Use MWT for any well with > 1 connection.
`pumped_concentration(ws, package="MAW-1")` gives the C of the extracted water (from MWT output
when present). MWT is outside the verified gwt template: state it.

### P12 flopy MAW observation ids are 0-based; flopy adds 1 when writing

Tested with two wells: `("h", "head", (1,))` meant for well 1 wrote `head 2` and returned well
2's head (15.945 vs 11.547 m), no error. `("q", "maw", (0, 0))` is well 1 connection 1. Use
boundnames for well-level obs. Also `icon` is the connection number, not the layer:
connections listed bottom-up ran identically (flows reported as 322.58/16.13/161.29 in icon
order); map each flow to its cell (`node2` in the MAW budget file) before naming layers.

Avoiding the trap: `maw_head(ws, well=1)` and `maw_flows(ws, well=1)` in
`skills_v2/tools/mf6_read.py` read the MAW head and budget files directly and take the
**1-based** well number as MF6 writes it (flopy packagedata ifno 0 = well 1). `maw_flows`
returns `q_conn` per connection in connectiondata order together with the 1-based GWF `node`
(and the 0-based `cellid` when the grid file is found), so layers come from the cell, not from
`icon`.

### P13 Signs and where the discharge is booked

`rate` < 0 pumps. MAW budget-file `GWF` and the `maw` observation: + = aquifer → well; the GWF
budget `MAW` entry and the .lst "MAW FLOW RATES" table: − for the same flow. A
`status constant` well books its discharge in CONSTANT (tested: RATE 0.0, CONSTANT −500.0);
adding rate −100 gave RATE −100 / CONSTANT −400 with the same aquifer flow. An `inactive` well
returns 3e30 for every observation, and `no_well_storage` makes the `storage` observation 3e30.

Sign table (same physical flow, pumping well):

| Source | Aquifer → well | Pumping |
|---|---|---|
| MAW budget file `GWF`, obs `maw`, `maw_flows()["q_conn"]` | + | |
| GWF budget `MAW`, .lst "MAW FLOW RATES" | − | |
| `rate`, RATE term, `maw_flows()["rate"]`, `total_rate` | | − |
| CONSTANT (status constant), FW-RATE | | − (water out) |
| STORAGE, `maw_flows()["storage"]` | | + = released from bore storage |
| `budget_term(..., "MAW")` on the GWF cbc | − (IN column = into the aquifer) | |

## Loud pitfalls (MF6 stops with an error; the check script prints the ERROR REPORT)

### P14 Over-pumping without rate reduction fails to converge

It does not dry quietly like WEL (gwf-builder P8). Tested (−600 m³/d, 10 m saturated): plain,
NEWTON alone, `flow_correction`, `rate_scaling` without NEWTON, and `head_limit` with NEWTON
all ended in "Simulation convergence failure". Working combinations: `rate_scaling` + NEWTON
(MODERATE, BICGSTAB) and `head_limit` without NEWTON. At −300 m³/d the plain well ran
(h_w = 2.10 m).

### P15 Radius and skin geometry

r_w ≥ r_eq: "Invalid calculated negative conductance (-237298.2) … skin transmissivity equals
or exceeds the aquifer transmissivity" (tested r_w = 2.0, 2.5, 5.0 m, Δx = 10: the message
blames the skin even for THIEM). SKIN with hk_skin ≥ K: "Invalid calculated transmissivity
contrast (.5)" (tested hk_skin = 20 and 10 with K = 10).

### P16 Heads below the well bottom

strt < bottom → "STRT for MAW well 1 … must be greater than or equal to the BOTTOM_ELEVATION";
constant `well_head` < bottom → the same for WELL HEAD. The check uses the bottom as typed,
before MF6 resets it to the lowest connected cell bottom (tested bottom 5, strt 3, cell bottom
0 → error; bottom 5, strt 20 → runs with bottom 0.00 in the .lst).

### P17 Connection data

ngwfnodes = 2 with three connections → "JCONN for well 1 must be greater than 1 and less than
or equal to 2"; two connections to the same cell (non-MEAN) → "Only one connection can be
specified for maw well 1 connection 1 to gwf cell (1,21,21) unless the mean condeqn is
specified". Both tested.

### P18 Flowing wells: `fwrlen = 0` crashes

"forrtl: error (73): floating divide by zero" on stdout and **no ERROR REPORT** in mfsim.lst
(tested fwcond 10, 1000, 1e4). With fwrlen = 1 m, IMS SIMPLE failed to converge; MODERATE (and
COMPLEX) converged.

### P19 Observation ids off by one (P12) with a single well

"HEAD multi-aquifer well must be greater than 0 and less than or equal to 1 (specified value
is 2)".

Always call `run_simulation(silent=True, report=True)` and show the buffer tail on failure.

## Notes

### Checks (`scripts/check_maw.py`, run by `tools/check_all.py`)

```bash
python skills_v2/tools/check_all.py WS                                        # all checks, default options
python scripts/check_maw.py WS --thiem 100 50                          # T R1: bore head vs Thiem (1 confined layer, steady)
python scripts/check_maw.py WS --thiem 100 50 --skin 2 0.5 10          # + CUMULATIVE skin: HK_SKIN R_SKIN K
python scripts/check_maw.py WS                                         # multi-layer: balances, per-layer flows
python scripts/check_maw.py WS --allow-reduction                       # rate_scaling/head_limit on purpose
python scripts/check_maw.py WS --theis 100 1e-4 20 --tmin 0.02         # T S H0: transient bore drawdown
python scripts/selftest.py --exe ./.bin/mf6                            # after changing flopy / MF6
```

Through check_all: `--pass "maw:--thiem 100 50"`, `--pass maw:--allow-reduction`, etc. Run
gwf-builder's `check_gwf.py` too for aquifer-side checks (its P1-P16) — check_all does this.
A reduced rate is a result to report ("delivered 350.8 of 600 m³/d"), not a detail.
Without the MAW budget file the continuity checks are [SKIP]ped and "rate delivered" is read from
the MAW records of the GWF budget (1 % tolerance, well storage not separated); without the MAW
head file the bore-head checks are [SKIP]ped. "per-connection inflows sum to the well discharge"
allows 1e-3 of the well's flow: an idle well with cross-flow showed 1.1e-4 at the solver closure
(bench3 HPK08).

### Reading results without mf6_read (what `read_maw` in the template does)

```python
hw = flopy.utils.HeadFile("ws/gwf.maw.hds", text="HEAD").get_alldata()[:, 0, 0, :]  # (ntimes, nwells)
cbc = flopy.utils.CellBudgetFile("ws/gwf.maw.cbc", precision="double")
g = cbc.get_data(text="GWF")[-1]            # one row per connection: node = well (1-based),
#   node2 = GWF cell node (1-based), q > 0 aquifer -> well
lay = [np.unravel_index(n - 1, gwf.modelgrid.shape)[0] + 1 for n in g["node2"]]
rate = cbc.get_data(text="RATE")[-1]["q"]    # delivered pumping (also FW-RATE, CONSTANT, STORAGE)
```

or the observation CSV (`head`, `rate`, `maw` per connection, `fw-rate`, `constant`,
`storage`). Aquifer heads around the well come from `gwf.hds` with `value_at` / `drawdown_at`;
at the well that is the cell head (P1), never the bore head.

### Sizing

Δx at the well ≥ 5·r_w, better ≥ 20·r_w (P3); r ≥ 5Δx for Thiem comparisons. Estimate the bore
drawdown: s_w ≈ |Q|/(2πT)·ln(R/r_w) (+ skin). If that reaches the screen bottom, use
rate_scaling + NEWTON (P7, P14).

### Not tested

Slanted / horizontal wells (`non_vertical_wells`, ANGLEDATA), MVR routing, DISV grids, MWE.

### P20 The well cell must be square among equal neighbours

Step 2b EPK05 (Sonnet v2.6.2): a grid-building gap left the MAW cell 12 m x 2 m (neighbour 12.04 m) instead of a uniform 2 m block: flowing discharge 21.77 vs 20.61 L/s (+5.6 %), well level +0.22 m. check_maw WARNs a THIEM / SKIN / CUMULATIVE well cell with dx/dy outside 0.67-1.5 or a row / column neighbour more than 1.5 x larger or smaller.

