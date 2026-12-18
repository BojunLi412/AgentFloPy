# PRT builder: details

Evidence for every pitfall in SKILL.md §2. Tested on MF6 6.6.2 and re-verified on
MF6 6.8.1 / flopy 3.11.0 unless marked as an mf6io rule.

The template `reference/prt_template.py` is a verified GWF + PRT model with four release
modes (`point`, `capture`, `weaksink`, `multilayer`) and two couplings (`fmi`,
`exchange`). Every mode passes `scripts/check_prt.py`, including an L/v travel-time
comparison and an analytical capture-zone comparison.

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 Particles pass through weak-sink wells by default

Tested, no stop option, 5 m³/d through-flow in the well cell: Q = 2.5, 5 and 10 m³/d all
kept an outflow face and 5/5 particles passed to the east boundary (2.5: x = 2000 m,
7481 d instead of the well at 2456 d). Only Q ≥ 20 (4x through-flow) captured them, as
did 100 (36/80 with or without stop options), so a strong-well test hides this bug. Do
not guess weak vs strong from Q; `check_prt.py --well` prints any outflow face.

### P2 `izone` alone does nothing; PRP `istopzone` must name the zone

The old builder (`src/agent/build_prt.py` ~407-441) set `izone=1` on the well but no
`istopzone`; its spec dicts ask for `"stop_at_weak_sink": True` (lines 53, 89, 125;
model_spec 146) but the value is never passed to `ModflowPrtprp`. Silently dropped: 0/5
stopped (P1). `istopzone=1` stopped 5/5 (istatus 6); `stop_at_weak_sink=True` alone
stopped 5/5 (istatus 3). Prefer the stop zone: it names exactly the cells you mean
(mf6io: `stop_at_weak_sink` applies to every weak-sink cell).

### P3 Every well needs WEL and IZONE entries

The old builder used only the first well. Tested with two weak wells, `izone` on well 1
only: the 2 particles aimed at well 2 passed through it to x = 2000 m; with both zoned,
4/4 stopped.

### P4 The release z is an ELEVATION, and MF6 does not check it against cellid

Tested in a 3-layer grid (top 30, botm 20/10/0) with the old code's cell (0, i, j) and
z = 0.5·top = 15 (inside layer 2): no error. The particle jumped to the cell corner
(200, 1000, 20), got a travel time of -5.9e11 d, and ran along the layer-1/2 interface.
With `grid.intersect(x, y, 15)` it went to layer 2 (the fast layer): 4492 d instead of
44925 d in the intended layer 1. x, y ARE checked (P15). Use z = mid-depth of the
intended layer from `botm`.

### P5 Do not use `local_z=True`

z = bot + z_local·(HEAD − bot), not scaled to the cell top. Tested (head ≈ 39, layers
20-30/10-20/0-10, z_local 0.5): layer 1 → 29.5; layer 2 → 24.5 (inside layer 1); layer
3 → 19.5, and that particle ran in layer 2 (5092 d instead of 44925 d). No error, except
the top layer (0.9 → z 37.1: "release point ... is above grid top"). Compute absolute z.

### P6 PRT DIS must equal GWF DIS; a mismatch is not an error

Tested: PRT botm = 2 with GWF botm = 0 ran normally (with or without GWFGRID) and gave
7188 d instead of 8985 d (-20 % = thickness ratio 8/10). `check_prt.py` compares the two
grids.

### P7 Without `extend_tracking=True` particles stop at the end of the last time step

Tested: PERLEN = 1 d, the particle moved 0.2 m and terminated with istatus 10 (a code not
listed in the 6.6.2 mf6io table). mf6io rule: the extension needs a steady-state last
period. Transient flow: tracking is allowed, but then set the simulation long enough and
say so.

### P8 Reading tracks

`t` is absolute simulation time: travel time is `t - trelease`. A particle is
`(iprp, irpt, trelease)`, not `irpt`: tested with release times 0 and 0.5 d, both end
points had irpt = 1 and `t` = 8985.0 / 8985.5. End points: `ireason == 3`; `istatus`:
2 boundary face, 3 weak sink, 5 no exit face (CHD, strong well), 6 stop zone, 7/8
inactive/dry. Binary `.trk` = CSV records (dtype in `.trk.hdr`; flopy 3.9-3.11 has no PRT
reader, so read the CSV), checked for every mode.

### P9 Compare capture width with the dividing streamline, not the asymptote

At 400 m upgradient of a 100 m³/d well (b = 10 m, q = 0.05 m/d) the half-width is
92.7 m, not Q/(2bq) = 100 m. Simulated: 180 m captured vs 185.5 m analytical; stagnation
point 34.4 m vs Q/(2πbq) = 31.8 m (10 m cells). The check's width tolerance (10 m here)
is tighter than the 14.5 m gap to the asymptote.

### P16 No backward tracking; a release inside a sink cell is useless

MF6 PRT has no backward option (checked in 6.6.2 and 6.8.1). Tested: 3 particles released
inside the 100 m³/d well cell ended at once (istatus 5, travel time 0, at the release
point). The old `well_cell` "reverse-style" release (`build_prt.py` 127-131, 238-247)
does exactly this. For "where does the well's water come from", release a forward grid
over the candidate area and keep the particles that end in the well.

### P17 Releases at the water table / riverbed need IFLOWFACE = -1 on RCH / RIV

PRT (prt-fmi.f90) assigns a GWF boundary flow to a cell face only if the package has an auxiliary named
`IFLOWFACE` (-1 top, -2 bottom); otherwise the flow is a source or sink spread through the cell volume.
Recharge then does not cross the top face, so the vertical velocity at the top of a recharge cell is 0
and a particle released ON the water table moves along it, its path set by round-off. MODPATH puts
recharge on the top face by default; PRT does not. Tested (`tools/audit_evidence/exp_prt_iflowface.py`:
1 row, 60 × 20 m columns, 4 layers with layer 1 convertible, recharge 5e-4 m/d, CHD at the east end, a
-3 m³/d well in layer 3 as a stop zone, 29 particles released along layer 1 with LOCAL_Z):

| case | release z_local | particles in the deep well | median travel time |
|---|---|---|---|
| RCH with IFLOWFACE -1 | 1.0 / 0.99 / 0.5 | 29 / 29 / 29 | 12 526 / 12 525 / 12 480 d |
| RCH without | 1.0 (water table) | 0 | 36 482 d |
| RCH without | 0.99 | 10 | 31 482 d |
| RCH without | 0.5 | 29 | 12 498 d |
| RIV (columns 2–15) with / without IFLOWFACE | 1.0 | 3 / 0 | 5 030 / 5 379 d |
| ONE layer, with or without, z 1.0 or 0.5 | — | 29 | 12 506 d (identical) |

bench3 (`review/shared_failures.md`): HPT02 (recharge across the water table) and HPT05 (riverbed release)
were missed by both Opus arms: 78.8 vs 33.3 yr median age, 219–924 vs 87 d; adding IFLOWFACE -1 alone gave
the reference. Fix: `ModflowGwfrcha(..., auxiliary=["IFLOWFACE"], aux={0: [-1.0]})` (list input: add -1 as
the aux column of every row; same for RIV/GHB under a riverbed); in a single-layer model it makes no
difference. Detect: `tools/audit_defaults.py` rule prt-iflowface FAILs releases on the top face / water table
of such cells when a layer lies below, WARNs within 10 % of the saturated thickness.

## Loud pitfalls (MF6 stops with an error)

### P10 FMI paths are relative to the PRT `sim_ws`

`gwf/gwf.hds` gave "Could not find file gwf/gwf.hds"; use `../gwf/gwf.hds`.

### P11 FMI needs NPF `save_specific_discharge` AND `save_saturation`

Missing spdis: "SPECIFIC DISCHARGE NOT FOUND IN BUDGET FILE". Missing saturation
(icelltype 0 and 1): "SATURATION NOT FOUND IN BUDGET FILE. SAVE_SATURATION AND SAVE_FLOWS
MUST BE ACTIVATED". The exchange coupling ran without saturation (8985 d). GWFGRID is
optional (same result without it) but include it.

### P12 PRT is solved by EMS

No solution: 'Required block "SOLUTIONGROUP" not found'. An IMS registered to PRT
crashes; the message varies between runs ("double free or corruption",
"forrtl: severe (174): SIGSEGV"). No ERROR REPORT in mfsim.lst; the message is only in
the run buffer, so always print the buffer tail of
`run_simulation(silent=True, report=True)` on failure.

### P13 One simulation: the GWF IMS must be listed before the PRT EMS

Otherwise: "The IMS specified for GWF must be listed in mfsim.nam before the EMS for PRT."

### P14 MIP `porosity` has no default

Omitted with no other array: 'Required block "GRIDDATA" not found'; omitted with
`izone`: "Error in GRIDDATA block: POROSITY not found".

### P15 (x, y) must lie in cellid

Row 0 is the NORTH edge. A row computed as `y // delc` gave "release point (x=203.0,
y=303.0) is not in cell 6051". Always derive cellid with `grid.intersect`. A release
point exactly on a cell face also stops PRT with an error (seen: y = 200 m on a 210-row
grid). Put release points strictly inside cells, or pick nrow/ncol so no face lands on a
release coordinate.

## Notes

### One simulation or two?

Both gave the same track records in all four modes (only `imdl` differs; max |Δt|,
|Δx|, |Δy| = 0). Default to **two** (`--coupling fmi`): `WS/prt` reads `WS/gwf`'s
`.hds/.cbc/.dis.grb` through FMI and can be re-run with new release points without
re-solving flow. One simulation with a `GWF6-PRT6` exchange (`--coupling exchange`) only
when a single run is required; then P13 applies.

### Retardation

MIP `retfactor=R` retards advection only: tested, R = 2 doubled 8985 d to 17970 d.
Dispersion needs gwt-builder.

### Check options and their limits

```bash
python skills_v2/prt-builder/scripts/check_prt.py WS --travel V --porosity N   # uniform flow; one V per layer if layered
python skills_v2/prt-builder/scripts/check_prt.py WS --well XW YW          # stop at a well: no pass-through
python skills_v2/prt-builder/scripts/check_prt.py WS --well XW YW --capture Q B QDARCY   # line release, capture zone
```

`WS` is the folder holding `gwf/` and `prt/`, or the single-simulation folder. Do not
combine `--travel` with a pumping well: the well speeds up the upgradient flow (tested:
1.563 vs 1.522 m/d, 2.7 %), so the uniform-flow L/v check fails although the model is
right. For capture-zone tasks use `--well ... --capture`. `--travel` also compares your V
with the model's qx/(n·R); `--porosity` is the user's value (tested: MIP 0.30 vs stated
0.25 fails 3 checks, L/v by 20 %). Well cells are the WEL cells of that column, so a
partially penetrating well works.

### Untested, mf6io rules only

Dry-but-active cells (Newton) follow PRP `DRY_TRACKING_METHOD` DROP (default) / STOP /
STAY; `DRAPE` moves a release from an inactive cell to the first active cell below;
otherwise istatus 7/8. Test before use.

### P18 Classify end points by icell, izone and istatus, never by coordinates

Step 2b HPT01 (Haiku v2.5 and v2.6.2): capture counted from the end-point coordinates with cell = floor(x / 20): particles stopped by the stop zone (istatus 6) sit on the recovery cell's north / east face (y = 620 or x = 920) and were assigned to the neighbour, i.e. counted as escaped; the bisection then pushed Q too high. answer.capture(ws, package=...) / zone= uses icell and izone of the end record (ireason 3).

