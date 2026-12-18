# MPX03 reference correction (2026-10-07)

Found in the reference review `review/refcheck_2026-10-07/bench4/report.md` (section MPX03).
The original files (`model.py`, `answer.json`, `verify.json`, `traps/`) are left in place unchanged.

## What was wrong

`model.py` picks the pit cells by testing the cell centres against the stated footprint with strict inequalities:

```
PIT = (1470.0, 1530.0, 1470.0, 1530.0)
inpit = (X > PIT[0]) & (X < PIT[1]) & (Y > PIT[2]) & (Y < PIT[3])     # X, Y = cell centres
```

On the prescribed grid (20 m cells from 0 to 3000 m) the cell centres are at 1470, 1490, 1510, 1530 m. The centres
at exactly 1470 and 1530 fail the test, so only 1490 and 1510 pass in each direction. The model therefore had a
2 x 2 = 4-cell pit (40 m x 40 m, 8 sheet-pile faces, 4 sealed layer-2 cells) instead of the "60 m x 60 m pit ...
(9 layer-1 cells)" of the request (12 sheet-pile faces, 9 sealed cells). All three key values came from the
4-cell pit.

## What changed

`model_corrected.py` is `model.py` with three changes and nothing else:

1. `PIT = (1460.0, 1520.0, 1460.0, 1520.0)`: a 60 m x 60 m pit on the grid lines, 3 x 3 whole cells with centres at
   1470, 1490 and 1510 m.
2. `build_run` asserts the pit cell count (9 on the 20 m grid, 36 on the 10 m check grid).
3. Outputs go to `answer_corrected.json`, `verify_corrected.json` and `traps_corrected/`, so running it does not
   overwrite the original outputs.

## Corrected values

| key | old (4-cell pit) | corrected (9-cell pit) | tolerance |
|---|---|---|---|
| `dewatering_day15_L_per_s` | 86.28596764055297 | 138.2375065862869 | rel 0.05 |
| `dewatering_day40_L_per_s` | 3.3811216892379945 | 4.796405406336767 | rel 0.08 |
| `head_monitor_L3_day40_m` | 7.65861889128424 | 7.460081311451667 | abs 0.05 |

## How the corrected values were verified

Runs are in `review/refcheck_2026-10-07/bench4/work/MPX03/` (`model_fixed.py`, logs in `fixed/`). `model_fixed.py`
has the same model code as `model_corrected.py`; only the output file names and comments differ.

- Reference as shipped: 4 pit cells, reproduces the old key exactly (`res_reference.json`).
- Time step halved (0.25 d): 138.117 / 4.7987 / 7.4617 (-0.09 %, +0.05 %, +0.0016 m).
- 10 m grid (not required, the grid is prescribed): 141.83 / 4.859 / 7.4459 (+2.6 %, +1.3 %, -0.014 m).
- Restart without TVK (sealed K and K33 written into NPF, day-20 heads as initial heads): identical to the primary
  run (138.2375 / 4.7964 / 7.4601).
- Placement of the pit. The footprint in the request (1470-1530 m) does not lie on the 20 m grid lines, so a 9-cell
  pit must be shifted by 10 m. The four possible 3 x 3 blocks give identical rates (symmetry) and monitor heads of
  7.4601 (x, y = 1460-1520), 7.4594, 7.4506 and 7.4498 m (`res_pit_*.json`). The range is 0.010 m against a
  tolerance of 0.05 m, so the corrected key covers every placement that honours "9 layer-1 cells".

`model_corrected.py` was written from `model_fixed.py` with the editing tools and had not been executed when this
note was written. Run it once (`python model_corrected.py`, with `PX_WORK` set to a work folder) and compare
`answer_corrected.json` with the table above.

## Listed traps with the corrected model

From `review/refcheck_2026-10-07/bench4/work/MPX03/fixed/log_traps.txt`. Shift relative to the corrected key;
"out" means outside the tolerance.

| trap | day 15 (L/s) | day 40 (L/s) | head (m) |
|---|---|---|---|
| TVK with K only (no K33) | 138.24 (0.0 %) | 121.36 (+2430 %, out) | 5.787 (-1.673, out) |
| STO ICONVERT 0 (Sy ignored) | 115.68 (-16.3 %, out) | 5.369 (+11.9 %, out) | 7.874 (+0.414, out) |
| HFB characteristic entered from m/s | 137.33 (-0.66 %) | 0.0444 (-99.1 %, out) | 7.527 (+0.067, out) |

Each trap still moves at least one key outside its tolerance, and each key is moved outside by at least one trap.

## Request text

Not changed. The corrected key is the answer of the request as written (60 m x 60 m, 9 layer-1 cells). Optional
clean-up for the owner, with no effect on grading: give the pit as x = 1460-1520 m, y = 1460-1520 m so that it lies
on the grid lines.

## For the key entry

Suggested `verification` text for `key/answers.json`:

> Corrected 2026-10-07 (ref/MPX03/CORRECTION.md): the original model had a 4-cell pit; the request has 9 cells.
> Corrected model: 138.2375 / 4.7964 L/s / 7.4601 m. Restart without TVK: identical. Time step halved:
> 138.117 / 4.7987 / 7.4617 (< 0.1 %). 10 m grid: 141.83 / 4.859 / 7.4459. The four 3 x 3 placements around the
> stated footprint give identical rates and heads of 7.4498-7.4601 m. Trap runs: [tvk_K_only_no_K33] day 40
> 4.796 -> 121.36, head 7.460 -> 5.787 | [sto_iconvert0_sy_ignored] day 15 138.24 -> 115.68, day 40 4.796 -> 5.369,
> head 7.460 -> 7.874 | [hfb_hydchr_from_m_per_s] day 40 4.796 -> 0.0444, head 7.460 -> 7.527.
