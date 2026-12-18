---
name: prt-builder
description: Build, run and check MODFLOW 6 particle tracking (GWF + PRT) in FloPy — forward pathlines, travel times, capture zones, particles stopping at pumping wells, release in layered grids, reading track/end-point files. Not for concentrations or plumes (use gwt-builder) or heat (use gwe-builder); the flow model itself follows gwf-builder.
---

# PRT builder

Start from `reference/prt_template.py` (MF6 6.8.1, flopy 3.11): a verified GWF + PRT
model with four release modes and two couplings, each passing `scripts/check_prt.py`
(L/v travel time, analytical capture zone). Default to **two simulations** (`fmi`:
`WS/gwf` + `WS/prt`, re-runnable without re-solving flow); `exchange` gave identical
tracks (details.md Notes). Evidence for every pitfall: `details.md`.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "how long to reach X", "travel time from A" | one PRP point at an absolute (x, y, z), `extend_tracking=True` | travel time = `t - trelease`; check with L/v, v = q/n |
| "capture zone", "which area feeds the well" | a line (column) of points upgradient of the well; `izone=1` in every well cell + `istopzone=1` | captured width vs the dividing streamline (P9) |
| "does water from A reach the well", any pumping rate | same stop zone on every well, always | without it, particles pass through a weak-sink well (P1) |
| "backward tracking", "where does the well's water come from" | a forward release GRID over the candidate area; keep particles that end in the well | no backward option; never release inside the well (P16) |
| "release in layer 2", "at depth", multi-layer grid | z = mid-depth of that layer from `botm`; cellid from `grid.intersect(x, y, z)` | never `0.5*top`, never LOCAL_Z (P4, P5) |
| "retarded / sorbing solute arrival" (advection only) | MIP `retfactor=R` | tested: R = 2 doubled 8985 d to 17970 d; dispersion → gwt-builder |
| "pathlines", "end points", "arrival positions" | OC `track_release/exit/terminate` + CSV (and binary) track file | an end point is `ireason == 3` (P8) |
| release location or depth not stated | **ask** | the answer depends on the layer and on which well is targeted |

## 2. Pitfalls

Tested on MF6 6.6.2 and re-verified on MF6 6.8.1 / flopy 3.11.0 unless marked mf6io rule.

- **P1 Silent. Particles pass through weak-sink wells by default; always use a stop zone.** Q = 2.5, 5, 10 m³/d: 5/5 passed to x = 2000 m (7481 d instead of 2456 d); only Q ≥ 20 captured, so a strong-well test hides it (details.md P1).
- **P2 Silent. `izone` alone does nothing; PRP `istopzone` must name the zone.** Without it 0/5 stopped; `istopzone=1` stopped 5/5 (istatus 6) (details.md P2).
- **P3 Silent. Every well needs WEL and IZONE entries.** With only well 1 zoned, the 2 particles aimed at well 2 passed through; both zoned: 4/4 stopped (details.md P3).
- **P4 Silent. The release z is an ELEVATION and MF6 does not check it against cellid.** z = 0.5·top with cell (0, i, j): travel time -5.9e11 d; layer 2 gave 4492 d instead of 44925 d (details.md P4).
- **P5 Silent. Do not use `local_z=True`; compute absolute z.** z_local is scaled to the head, not the cell top: the layer-3 particle ran in layer 2 (5092 d instead of 44925 d) (details.md P5).
- **P6 Silent. PRT DIS must equal GWF DIS; a mismatch is not an error.** PRT botm 2 vs 0 gave 7188 d instead of 8985 d (-20 %) (details.md P6).
- **P7 Silent. Set `extend_tracking=True` (needs a steady last period, mf6io rule).** Without it the particle moved 0.2 m and stopped with istatus 10 (details.md P7).
- **P8 Silent. Travel time is `t - trelease`; a particle is `(iprp, irpt, trelease)`, not `irpt`.** Two releases both had irpt = 1 (t = 8985.0 / 8985.5); end points are `ireason == 3` (details.md P8).
- **P9 Silent. Compare capture width with the dividing streamline, not the asymptote Q/(bq).** 180 m captured vs 185.5 m analytical (asymptote 200 m); stagnation 34.4 vs 31.8 m (details.md P9).
- **P16 Silent. No backward tracking; a release inside a sink cell is useless.** 3 particles in the well cell ended at once (istatus 5, travel time 0); release forward instead (details.md P16).
- **P17 Silent. A release at the water table or on a riverbed needs `IFLOWFACE = -1` on that RCH / RIV.** Without it PRT spreads the flow through the cell and vz = 0 at the top face: 0/29 vs 29/29 particles reach a deep well, median 36 482 vs 12 526 d; one layer: no effect; audit FAILs (details.md P17).
- **P18 Silent. Classify end points by icell, izone and istatus, never by coordinates.** Stop-zone end points lie exactly on the cell face, so floor(x / dx) puts them in the neighbouring cell: step 2b HPT01 counted captured particles as escaped (details.md P18).
- **P10 Loud. FMI paths are relative to the PRT `sim_ws`.** `gwf/gwf.hds` → "Could not find file"; use `../gwf/gwf.hds` (details.md P10).
- **P11 Loud. FMI needs NPF `save_specific_discharge` AND `save_saturation`.** "SPECIFIC DISCHARGE NOT FOUND" / "SATURATION NOT FOUND IN BUDGET FILE" (details.md P11).
- **P12 Loud. PRT is solved by EMS, never IMS.** IMS on PRT crashes (SIGSEGV, "double free"); the message is only in the run buffer (details.md P12).
- **P13 Loud. One simulation: the GWF IMS must be listed before the PRT EMS.** "The IMS specified for GWF must be listed in mfsim.nam before the EMS for PRT" (details.md P13).
- **P14 Loud. MIP `porosity` has no default.** 'Required block "GRIDDATA" not found' / "POROSITY not found" (details.md P14).
- **P15 Loud. (x, y) must lie in cellid; row 0 is the NORTH edge; derive cellid with `grid.intersect`.** `y // delc` → "release point ... is not in cell 6051"; a point on a cell face also stops PRT (details.md P15).

Always call `run_simulation(silent=True, report=True)` and print the buffer tail on failure.

## 3. Workflow

1. **Restate** in one block: grid and layers, flow drivers, K, porosity, every well (m³/d),
   release points as absolute (x, y, z) in m with the intended layer, stop rules, output.
2. **Size it:** q = K·i, v = q/n, time L/v; for a well x0 = Q/(2πbq), far half-width
   Q/(2bq). Never predict weak vs strong from Q: always use the stop zone (P1).
3. **Copy the template** with the mode that fits: `point` (travel time), `capture` (line
   release, capture zone), `weaksink` (stop at a weak well), `multilayer` (layered
   release); coupling `fmi` (default) or `exchange` (P13). Keep the `PITFALL` comments.
4. **Check:** `python skills_v2/tools/check_all.py WS` (WS holds `gwf/` + `prt/`, or the
   single simulation), then with `--pass "prt:ARGS"`: `--travel V [V_LAYER2 ...]
   --porosity N` (uniform flow, the user's porosity; never with a pumping well),
   `--well XW YW` (no pass-through), `--well XW YW --capture Q B QDARCY` (capture zone),
   `--allow-timeout` only if particles are meant to stop at the end. Limits: details.md
   Notes. A FAIL is a finding to report or fix; never drop it.
5. **Read results** from the CSV track file (`prt.trk.csv`) with
   `skills_v2/tools/mf6_read.py`: `icell(grb, x, y, layer)` for 1-based cell numbers,
   `particles_ending_in(track_csv, cells)` for end points in a well or zone; travel time
   = `t - trelease` on `ireason == 3` rows (P8).
6. **Report:** travel times (min/median/max) vs L/v, how many particles ended in each
   well and with which istatus, captured width vs the dividing streamline, and any
   particle that left through a boundary or stopped for another reason.

## 4. Hand-offs

- Flow model → gwf-builder first. Concentrations, dispersion, breakthrough → gwt-builder
  (PRT is advection, optionally retarded by RETFACTOR). Temperature → gwe-builder.
  DISV grids → disv-builder.
- Dry-but-active cells, DRAPE: untested mf6io rules only (details.md Notes); test first.
- Transient flow: tracking is allowed, but P7 requires a steady final period for
  `extend_tracking`; otherwise run long enough and say so.
