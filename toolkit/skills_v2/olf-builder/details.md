# OLF builder: evidence and notes (EXPERIMENTAL)

## Status

**Verified on MF6 nightly 6.9.0.dev0+67116fb** (`$MF6_DEVELOP`, default `/opt/agentflopy/envs/mf6-develop/mf6` from `scripts/get_mf6_develop.sh`,
installed by flopy get-modflow outside the repo; it reports itself as `6.9.0.dev0+67116fb.dirty`). All
template modes run to Normal termination and pass check_olf.py with their analytical option. The
selftest's RUN level is 15/15. Every pitfall below was reproduced by a run (2026-10-01).

**The release MF6 6.8.1 (`.bin/mf6`) refuses OLF** (P13). With it, the skill runs at PARSE level:
the input parses and the static checks run, but nothing is simulated.

OLF itself is a develop-mode model in MF6 and is not in `mf6io.pdf`. Results apply to this nightly.
Re-run `scripts/selftest.py --require-run` after changing the executable.

**Spec.** The 6.8.1 distribution at `/opt/agentflopy/mf6.8.1_linux/`:
- `dfns/olf-*.dfn` and `exg-olfgwf.dfn`;
- `src/Model/OverlandFlow/olf.f90`;
- `src/Model/SurfaceWaterFlow/swf-*.f90` (shared with CHF: see chf-builder, whose P1/P12 agree);
- `src/Exchange/exg-swfgwf.f90`.

**Formulation (source, confirmed by runs).** Diffusive wave, one stage per cell, depth d = stage − BOTTOM.
- **Face flow:** Q = C (stage_m − stage_n), with C the harmonic mean of
  unitconv · A R^(2/3) / n / Δx / √|∇stage|.
  - The upstream depth is used on both sides of the face.
  - The sheet is wide (R = d).
  - unitconv = LENGTH_CONVERSION^(1/3) · TIME_CONVERSION.
  - Depth is smoothed to 0 over 1e-6 m; |∇stage| is the cell-centered gradient, floored at 1e-10.
- **STO:** area · Δd / Δt.
- **PCP:** rate · cell area.
- **EVP:** rate · cell area · a reduction factor.
- **ZDG:** width d^(5/3) √slope / rough · unitconv_ZDG.
- **CDB:** width · d · √(g′ d).
- **Exchange:** q = bedleak · cfact · s(max(h_s, h_g) − land) · (h_g − h_s), positive into OLF.

## Verification (template modes, nightly, `selftest.py --require-run`)

| Mode | Reference | Result | check tolerance |
|---|---|---|---|
| plane (DIS2D and DISV2D, identical) | outflow = rain × area = 120 m³/d | 120 − 2.3e-9 (1.9e-9 %) | 0.5 % |
| plane | steady KW depth at the downstream face h = (r x_f/α)^0.6 | max 0.739 % (cell 1), mean 0.256 %; outlet 9.37288 mm = ZDG formula | 2 % |
| plane | seconds-unit twin (no conversions) | max \|Δdepth\| 2.1e-8 m over all times | (manual) |
| rising (DIS2D and DISV2D, identical) | KW t(Q = 50 % Q_eq) = 0.5^0.6 t_e = 7.421 min (t_e 11.25 min) | 7.421 min (0.0015 %); 75 %: +0.61 %, 90 %: +4.7 %, 99 %: +22 % (diffusion near equilibrium) | 2 % (t50) |
| depression | final ponded volume = volume below the spill (0.892 m) 481.920 m³ | 481.963 m³ (0.0089 %) after 6 h rain + 1 d; balance 540 − 58.037 − 481.963 = −4.7e-7 m³ | 1 % |
| depression | CDB Q = width d √(g d) · 86400 | equal to 5 digits at 0.25–13 mm depth | (manual) |
| coupled | exchange OLF = −GWF (cumulative) | −7.864 / +7.864 m³ | rel 1e-4 |
| coupled | exchange recomputed from the stage and head files | 1.14451 vs 1.14451 m³/d (2.3e-6) | rel 1e-3 |
| coupled | total balance: PCP 120 − ZDG 112.1297 + CHD 0.062 + FLOW-JA-FACE-CHD 0.3713 = dS_olf 0.0064 + dS_gwf 8.297 | −6.7e-5 % | 0.1 % |
| all | stage-file balance (Σ area Δd vs list-file volumes) | ≤ 5.5e-5 % of gross inflow | 0.1 % |
| all | MF6 budget % discrepancy (cumulative) | 0.00 % | 1 % |

Coupled mode details:
- **Geometry:** 50 × (4 m × 2 m) cells over a 10 m unconfined aquifer (K 1 m/d, sy 0.2); bedleak 1 /d.
- **Initial water table:** 0.35 m deep at the divide, rising to 0.10 m above land at the toe, where
  a GWF CHD 0.10 m above land acts as a spring.
- **Results:** infiltration 8.395 m³ and exfiltration 0.534 m³ over 12 h. At the end, 10 cells
  exfiltrate (1.14 m³/d) and 40 infiltrate.

Readers verified on this output:
- `read_stage` equals flopy `HeadFile(text="STAGE")` (max |Δ| 0.0).
- `budget_series` equals `CellBudgetFile` (0.0).
- `list_budgets` / `olf_exchange` match the printed tables; the exchange matches the formula from the heads.
- `mf6_read.budget_term` also reads OLF `.bud` and `.lst` files (ZDG −120, FLOW-JA-FACE 1.1445, PCP volume 10.0).

## Pitfalls

### P1 Silent. DFW needs TIME_CONVERSION; ZDG and CDB ignore it (run)
Manning n is in SI seconds. DFW applies unitconv = LENGTH_CONVERSION^(1/3) · TIME_CONVERSION
(86400 for DAYS). ZDG and CDB are created before DFW reads its options (`swf.f90 create_packages`:
`dfw_cr` only allocates, then `create_bndpkgs` copies `dfw%unitconv` = 1). So they always work in
seconds.

**This corrects the 6.8.1 source reading**, which assumed they were converted. Runs on the plane
(2 h of rain, 1.2 m/d):
- DFW TIME_CONVERSION omitted: outflow 2.59 instead of 120 m³/d. The mid-plane depth is 100 mm
  (all the rain stored) instead of 6.20 mm.
- ZDG rough = n (0.03): the outlet carries only 0.82 m³/d (= d^(5/3) √0.01 / 0.03 in seconds).
  The lower 25 cells pond into a flat pool 0.431 m deep at the outlet.
- ZDG rough = n / 86400: outflow 120.000 m³/d and outlet depth 9.37288 mm = ZDG formula. It
  matches the seconds-unit twin to 2.1e-8 m.
- CDB width = 4 m on the depression: Q = 0.0477 m³/d (g in m/s²), so 540 m³ stays ponded instead
  of 482 m³. Width × 86400 gives Q equal to the days formula to 5 digits.

OLF runs silently with the wrong outlet; chf-builder saw a convergence failure for ZDG rough = n (its P12).
Use `tools_olf.zdg_rough(n)` and `cdb_width(w)`. check_olf FAILs on both (selftest `neg_no_timeconv`,
`neg_zdg_seconds`, `neg_cdb_seconds`).

### P2 Silent. IC STRT is a stage (elevation), not a depth (run)
Plane with STRT = 0 (a "dry" depth) on land 0.01–0.99 m:
- Normal termination with min depth −0.99 m;
- after 2 h the outflow is 11.99 instead of 120 m³/d, because 9.5 of the 10 m³ of rain went into
  filling the negative storage.

Dry start: STRT = BOTTOM. check_olf FAILs (selftest `neg_strt_depth`), and its run check "no negative
depth" FAILs too (min −0.9896 m).

### P3 Silent. Storage has no floor: a stage below land is negative water (run)
STO = area · (stage − bottom) without clipping. Example: a 1 m² dry cell over a water table 1 m deep
with a FIXED_CONDUCTANCE exchange (bedleak 1).
- The cell loses 0.99 m³/d.
- After 0.1 d its depth is −0.0947 m, and STO books +0.0947 m³ of water out of nothing.

The default exchange, DFW and ZDG/CDB shut off below land (P7). EVP keeps a tiny dry-cell rate (P22).
check_olf FAILs below −1e-4 m when the negative volume exceeds 0.1 % of the gross inflow volume (WARN below
that). A bench run (FIXED_CONDUCTANCE, 30 mm/h storm then 3 h dry) ended with every cell 2–4.6 cm below land:
4184–10410 m³ created, 56–140 % of the 7440 m³ of rain; its outlet volume (the asked quantity) was still right.

### P4 Silent. PCP is a rate in model units on the full cell area (run)
Plane: PCP 120.000 m³/d = 1.2 m/d × 100 m², including the dry cells at the first step. There is no
infiltration term: infiltration is the exchange or nothing. Conversions:
- 50 mm/h = 1.2 m/d;
- mm/h typed as m/d is ×41.7, and mm/d typed as m/d is ×1000.

check_olf WARNs above 2 m/d, after converting the model's TIME_UNITS / LENGTH_UNITS (a seconds model is
compared in m/d too).

### P5 Silent. Exchange CFACT for OLF is an AREA (run)
Single 1 m² cell, ponded 0.1 m over a water table 1 m deep, bedleak 1:
- cfact 1.0: q = −1.100 m³/d;
- cfact 0.5: q = −0.550 m³/d.

In the template, cfact = DELR (4) instead of the area (8) halves the conductance. check_olf FAILs
(selftest `neg_cfact_length`). CHF uses a length here; see chf-builder.

### P6 Silent. The exchange gradient has no RBOT; the GWF top is not used (run)
1 m² cell, ponded 0.1 m, bedleak 1. Infiltration = bedleak · area · (pond + water-table depth):

| Water-table depth | Infiltration (m³/d) |
|---|---|
| 0.5 m | 0.600 |
| 1 m | 1.100 |
| 5 m | 5.0999 |
| 5 m, GWF top 2 m below land | 5.0999 (identical) |

For a deep water table, use bedleak = K_soil / (distance from land to the water table), or UZF.

### P7 Silent. The exchange is 0 on a dry surface over a deeper water table; FIXED_CONDUCTANCE is not (run)
Dry cell (STRT = land) over a water table 1 m deep: q = −4.9e-20 m³/d, depth 0. With
FIXED_CONDUCTANCE: q = −0.99 m³/d and the depth reaches −0.0947 m (P3). check_olf WARNs on
FIXED_CONDUCTANCE before a run; after a run it notes it (INFO) and the negative-depth check measures the effect.

### P8 Silent. No depression-storage, ponding-depth or wet/dry parameter (run)
OLF STO has only STEADY-STATE/TRANSIENT, and DFW has a fixed 1e-6 m smoothing. Ponding comes only from
the topography. The depression mode ponds to the volume below the spill: 481.963 vs 481.920 m³
(0.009 %). Sub-grid depression storage, interception and initial abstraction must be built into
BOTTOM or subtracted from PCP; say so in the answer.

### P9 Silent. ZDG width, slope and rough are inputs; slope 0 gives no outflow (run)
Plane, steady:

| ZDG input | Outlet depth | Outflow |
|---|---|---|
| width 1, slope 0.01 (template) | 9.37 mm | 120 m³/d |
| width 2 | 6.18 mm (2^−0.6) | 120 m³/d |
| slope 0.04 | 6.18 mm (identical to width 2: Q ∝ width √slope) | 120 m³/d |
| slope 0 | 432 mm pond | 0, Normal termination, no error |

Width = the face the water leaves through (DELC for an east/west edge). check_olf FAILs slope ≤ 0
and WARNs on a width that is not a face width.

### P10 Silent. CDB is critical depth: Q = width · d · √(g d); it ignores n (run)
Depression spill (4 m): MF6 Q equals 4 · d · √(9.80665 d) · 86400 to 5 digits:
- 11.917 m³/d at 0.495 mm;
- 1624.7 m³/d at 13.1 mm;
- 4.2636 m³/d at 0.249 mm.

This holds only with width × 86400 (P1). Use CDB for a free overfall or spill, and ZDG for a
continuing slope.

### P11 Silent. DIS2D has no TOP (BOTTOM = land surface); a 3-integer cellid runs silently (run)
- "row col" cellids are applied as intended: plane PCP 120.000 m³/d. DISV2D "icell2d" gives
  identical results.
- **Silent:** "1 1 j 1.2" (3 integers on DIS2D) runs to Normal termination. All 50 rows land on cell
  (1,1) with rate = j m/d: PCP 2550 m³/d instead of 120 (×21).
- **Loud:** a 1-integer cellid ("Could not read variable of type DOUBLE PRECISION from ... '1 1.2'")
  and a non-number ("Error converting "abc" to a real number"). The nightly reads PERIOD blocks; the
  release stops before them.

check_olf FAILs rows without exactly cellid + values (selftest `neg_pcp_3index`).

### P12 Loud. DIS2D grid arrays are read one grid row per READ (run, release and nightly)
A 15 × 15 BOTTOM written 10 values per line gives "Error reading data for array BOTTOM.
end-of-file during read". Start every grid row on a new line (`tools_olf.array_lines(..., ncol)`).
Node-shaped arrays (STRT, MANNINGSN) are read as one block. check_olf FAILs (selftest `neg_row_layout`).

### P13 Loud. The release MF6 6.8.1 refuses OLF (run)
`.bin/mf6` (`-dev`: "develop version F") writes "OLF is still under development, install the nightly
build or compile from source with IDEVELOPMODE = 1." and exits with code 2. The same happens with
`-m validate`. It parses mfsim.nam, the name files, DIS2D/DISV2D, DFW, IC, STO, OC options and the
exchange data first; PERIOD blocks are not read.

Use the nightly. check_olf FAILs "OLF ran (develop build needed)" unless `--parse-only`
(selftest PARSE level, `neg_release_gate`).

### P14 Silent. The output is STAGE (elevation): depth = stage − BOTTOM (run)
OC uses `STAGE FILEOUT` / `SAVE STAGE`, and the binary record text is "STAGE". flopy reads it with
`HeadFile(text="STAGE", precision="double")`, identical to `tools_olf.read_stage`. Mapping the stage
as depth adds the land elevation: on the plane that is 0.01–0.99 m against a 0.9–9.4 mm sheet.
Use `olf_depth`.

### P15 Silent. Exchange flows are not in the budget files; read them from the list files (run)
- The coupled olf.bud holds only STORAGE, FLOW-JA-FACE (internal faces), ZDG and PCP.
- The exchange is the `FLOW-JA-FACE` row labelled `OLF-GWF_1` in olf.lst and gwf.lst
  (`tools_olf.olf_exchange`, `olf_volumes`; positive into OLF = exfiltration).
- OC `PRINT BUDGET ALL` is needed for a series.
- Recomputing it from the heads agrees to 2.3e-6.

### P16 Silent. An extra integer in EXCHANGEDATA shifts bedleak and cfact without an error (run)
Rows "1 j 1 1 j 1 8" (an extra 1) run normally, with bedleak = 1 and cfact = 1 instead of 8.
Template infiltration was 7.563 instead of 7.861 m³. Removing an integer is loud. Cellids: DIS2D 2,
DISV2D 1, GWF DIS 3. check_olf FAILs rows with the wrong count (selftest `neg_exg_extra`).

### P17 Silent. Compare kinematic-wave depth at the downstream face, not the cell center (run)
DFW uses the upstream depth on each face, so a cell's depth carries the flux through its downstream
face. On the plane (Δx = 2 m):
- against h(x_face): 0.17–0.74 % in every cell;
- against h(x_center): up to 12.1 % in interior cells.

check_olf uses the face.

### P18 Loud. A dry surface over a water table makes the exchange stiff: overflow or non-convergence (run)
Over a dry cell, d(exchange)/d(stage) ≈ bedleak · area · (land − h_g) / 1e-6, because of the 1e-6 m
smoothing. In the outer iterations the OLF stage and GWF head flip sign (±0.7 mm, ±4 mm in a 12 s step).

Template coupled geometry, fixed steps, IMS MODERATE:

| Bedleak | 2-min steps | 1-min steps |
|---|---|---|
| ≤ 1 | run | |
| 1.5 and 2 | crash: `forrtl: error (72): floating overflow` (exit 134, no ERROR REPORT) | 2 runs |
| 5 and 20 | convergence failure | |

Things that do not fix it:
- COMPLEX is erratic: it fails at bedleak 0.5, 1, 1.5 and passes at 2, 5, 20.
- A 1 mm wet start does not help.
- A single cell needs 3.6 s steps.

**Fix: ATS** (`tools_olf.write_tdis(..., ats=(1e-4, 1e-6, 2/1440, 1.5, 5))`: start 8.6 s,
minimum 0.086 s, maximum 2 min, growth ×1.5, cut ÷5 after a failure).
- Bedleak 0.5–100: all run (370–448 steps, ≤ 17 s).
- At bedleak 1 the results agree with fixed 1-min steps to 0.04 % (infiltration 7.864 vs 7.861 m³).
- ATS cannot retry a floating-overflow crash, so keep the small dt0.

check_olf reports a crash without an ERROR REPORT (selftest `neg_fixed_steps`).

### P19 Silent. Exchange at a GWF constant-head cell is booked in GWF as FLOW-JA-FACE-CHD (run)
`swf_gwf_chd_bd` adds the exchange at CHD cells as a separate GWF row (`OLF-GWF_1-CHD` in `olf_volumes`
keys). In the coupled mode, the toe CHD supplies 0.0621 m³ in its CHD row plus 0.3713 m³ in the
FLOW-JA-FACE-CHD row. A total balance with the CHD row only is off by 0.3713 m³ (4.5 % of 8.30 m³).
check_olf counts it as a GWF boundary term.

### P20 Loud. A flat ponded surface needs more linear iterations: INNER_MAXIMUM 1000 (run)
|∇stage| → floor 1e-10 on a flat pool raises DFW conductance up to 1e5 times. The depression
drainage with IMS INNER_MAXIMUM 300 stops with "convergence failure" (period 2, step 17: 300 inner
iterations per outer).

| Change | Result |
|---|---|
| INNER_MAXIMUM 1000 (template default) | runs |
| INNER_RCLOSE 1e-6 | runs (same volume to 1e-8) |
| PRECONDITIONER_LEVELS 7 | floating overflow |
| COMPLEXITY COMPLEX | fails in period 1 |

### P21 Silent. Hydrograph timing depends on the time step: keep Δt ≤ t_e/15 (run)
Rising plane (t_e = 11.25 min), error of t50 against the kinematic wave:

| Δt | t50 error |
|---|---|
| 5 s | 0.0015 % |
| 20 s | 0.06 % |
| 40 s | 0.39 % |
| 120 s | 3.9 % |
| 360 s | 24 % |

All of these converge (implicit scheme, no Courant limit). The plane outlet Courant number at 30 s
is 3.7, and the steady answer is still exact. Size Δt from `kw_equilibrium_time()`.

### P22 Silent. EVP on a dried cell keeps a tiny rate with no storage behind it (run)
1 cell (2 m²), ponded 0.1 m, EVP 0.01 m/d:
- depth 0.050 m at 5 d (exact);
- dry at 10 d, depth then held at 7.5e-9 m (reduction depth 1e-6 m), never negative.

After drying, EVP still removes 3.4e-6 m³/d while storage supplies 1.7e-9. The step rate discrepancy
is −199.8 %, and the cumulative error after 10 dry days is −0.39 % (0.0008 m³). check_olf judges
the cumulative %; check the EVP total against the ponded volume when evaporation matters.

## Kinematic-wave reference (tools_olf)

α = √S0 / n · TIME_CONVERSION; q = α h^(5/3) per unit width.
- Steady: h(x) = (r x / α)^0.6.
- Equilibrium time: t_e = (L / (α r^(2/3)))^0.6.
- Rising limb: Q(t) = W α (r t)^(5/3), t50 = 0.5^0.6 t_e.

Plane values: α = 288 000, h(L) = 9.373 mm, t_e = 11.25 min, t50 = 7.421 min.

## When OLF and when the verified alternatives

| Need | Verified on the release build | OLF adds (nightly only) |
|---|---|---|
| how much rain does not infiltrate | UZF REJ-INF (uzf-builder P7, P8) | where it flows, how deep, how fast |
| groundwater seepage at land surface | DRN at land surface (uzf-builder P12) | ponding and routing of the seepage (exfiltration, P19) |
| rejected infiltration reaching a stream | UZF + MVR + SFR (mvr-builder) | sheet-flow travel time |
| flood depth, inundation, outlet hydrograph, ponding | none | everything (experimental) |

## Selftest

- `selftest.py --require-run` (nightly) gives RUN level, 15/15:
  - 5 modes, each checked with its analytical option;
  - 10 negative controls caught: P1 ×3, P2, P5, P11, P16, P12, DFW typo, P18.
- `selftest.py --exe ./.bin/mf6` (release) gives PARSE level, 15/15 (the gate control replaces P18).
  `--require-run` then exits 1.
