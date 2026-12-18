---
name: chf-builder
description: EXPERIMENTAL. MODFLOW 6 CHF channel-flow model (1D diffusive wave on a DISV1D channel network, CXS cross sections, FLW/ZDG/CDB/CHD boundaries, CHF-GWF exchange) written as text files (flopy 3.11 has no CHF classes). Verified on MF6 nightly 6.9.0.dev0+67116fb; the MF6 6.8.1 release build refuses CHF. Load when the user needs backwater, flow reversal, critical-depth outfalls or flood-wave attenuation in channels. For streamflow, gaining/losing streams and depletion use sfr-builder (verified on the release).
---

# CHF builder (EXPERIMENTAL)

**Status.** Verified on MF6 nightly 6.9.0.dev0+67116fb (`tools_chf.NIGHTLY_EXE`, the default `--exe` when it
exists): every template mode runs to Normal termination and matches its analytical reference (details.md
"Verification per mode"). The MF6 6.8.1 release (`.bin/mf6`, default of the other skills) refuses CHF (P10):
with it only the input can be checked. Experimental = one nightly build, one geometry family; say so.

**Units:** m and d. Flow m³/d; MANNINGSN in s/m^(1/3) with DFW `TIME_CONVERSION 86400`; ZDG ROUGH = n/86400,
CDB WIDTH × 86400 (P12); BEDLEAK 1/d; CFACT m² with FIXED_CONDUCTANCE. Cells, vertices, sections are 1-based.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| streamflow, stage from Manning, gaining/losing stream, depletion, solute in the stream | **SFR (sfr-builder)** | verified on the release; CHF adds nothing here |
| backwater from a lake/tide/dam, flow reversal, junction backwater | CHF + CHD (fixed stage) outlet | nightly only (P10) |
| flood wave, hydrograph routing, attenuation | CHF mode wave: steady base period, then TRANSIENT | P7 dt, dx, CENTRAL_IN_SPACE |
| uniform channel, normal or critical depth at an outfall | mode uniform `--outlet zdg|cdb|chd --section wide|rect` | P4, P5, P12 |
| channel network, confluence | mode network: ONE shared junction vertex | P2 |
| channel exchanging water with an aquifer | mode coupled (CHF + GWF + CHF6-GWF6, one IMS) | P6, P13; SFR twin as reference |
| channel that dries over a deep water table | **SFR** | P13 |
| only a release MF6 may be used | SFR, or CHF input checked and "NOT RUN" | P10 |
| geometry, n, width, section, inflow or outlet condition not stated | **ask** | never invent them |
| "the streambed lines the wetted perimeter", banks leak too | CHF-GWF exchange without FIXED_CONDUCTANCE, CFACT = reach length per cell, CXS with the banks | WIDTH in C = BEDLEAK x CFACT x WIDTH is the wetted perimeter from the CXS at the current depth (P6); FIXED_CONDUCTANCE (w x L) only for a bed-only leakance |

## 2. Pitfalls (MF6 nightly 6.9.0.dev0+67116fb / flopy 3.11.0; evidence in details.md)

- **P1 Silent. Manning's n needs DFW `TIME_CONVERSION 86400` in a model in days.** Omitted: Normal termination, depth 128.70 vs 0.267 m (×482) at cell 10 (details.md P1).
- **P2 Silent. Cells connect only through a shared vertex NUMBER, and all cells at a junction connect.** Cross-flow tributary end to end 7 995 m³/d; coincident unshared vertices: crash "floating overflow" (details.md P2).
- **P3 Silent. IC STRT is a stage, not a depth.** Depth 0–3 m starts converge (6–13 outer); STRT below BOTTOM: convergence failure (details.md P3).
- **P4 Silent. No CXS → R = d (0.2669567 m); walled CXS → R = A/P (0.2726878 m); ZDG IDCXS must match DFW's.** Mismatch: outlet at the wide depth, drawdown (details.md P4).
- **P5 Silent. Outlets: ZDG = normal depth, CDB = critical depth, CHD = fixed stage; rows read only at run time.** CDB 0.100653 vs 0.100641 m (0.011 %) (details.md P5).
- **P6 Silent. Exchange: C = BEDLEAK·CFACT with FIXED_CONDUCTANCE, else BEDLEAK·CFACT·WIDTH; into channel = C(h − stage).** CFACT area without FIXED: +34 %; vs SFR/RIV twin 0.065 % (details.md P6).
- **P7 Silent. Waves: numerical diffusion from upstream weighting and dt.** 2 min/200 m: peak rise 0.776 of Hayami; 0.5 min/100 m CENTRAL_IN_SPACE: 0.961, peak time 0.2 % (details.md P7).
- **P8 Silent. flopy cannot read CHF output; the QOUTFLOW file holds the STAGE.** Identical at 1441 times; exchange only in the listing CHF-GWF_1 rows; use tools_chf (details.md P8).
- **P9 Silent. "Accepted by the loader" is not "correct".** Release accepts 15 of 28 tested errors; 4 still run wrong on the nightly; always run check_chf (details.md P9).
- **P13 Silent. No bottom cap; a dry channel over a deep water table sinks below its bed.** h 1.26 m below bed: −29 910 vs capped ≈ −4 685 m³/d; dry: stage −2 m, discrepancy −159 % (details.md P13).
- **P10 Loud. The MF6 6.8.1 release refuses CHF; the nightly runs it.** "CHF is still under development"; `-dev` says F for both: use `chf_supported(exe)` (details.md P10).
- **P11 Loud. Loader errors.** OC `HEAD` instead of `STAGE`, no IC/DFW, NODES ≠ array length, 3-value CXS rows (details.md P11).
- **P12 Loud. ZDG and CDB ignore DFW TIME_CONVERSION.** ZDG ROUGH = n: convergence failure; n/86400: exact in 1 iteration; CDB WIDTH × 86400 (details.md P12).

## 3. Workflow

1. **Restate** in one block: cells and vertices (lengths from x, y), junctions (one shared vertex), WIDTH,
   BOTTOM, slope, n (P1), section (P4), inflow (FLW m³/d), outlet type (P5, P12), steady/transient, dt and dx
   (P7), aquifer and exchange (P6, P13). State: EXPERIMENTAL, nightly MF6 required (P10). Offer SFR when it fits.
2. **Size** with tools_chf: `normal_depth(q, n, w, S, shape="wide"|"rect")`, `critical_depth`, `celerity`,
   `diffusivity`, `hayami_outflow`; Courant c·dt/dx ≤ 1 and dx ≲ D/c for waves.
3. **Copy** `reference/chf_template.py` with the mode that fits (uniform, wave, network, coupled). It writes
   CHF text with `tools_chf` (ZDG/CDB rows via `zdg_row`/`cdb_row`), GWF with flopy, patches mfsim.nam with
   `add_chf_to_mfsim` (after `write_simulation`), writes `expected.json`. Keep the `PITFALL` comments.
4. **Check:** `python skills_v2/chf-builder/scripts/check_chf.py WS` plus `--manning wide|rect`,
   `--outlet-depth D`, `--junction`, `--wave X C D`, `--exchange --exchange-ref Q` (values in expected.json;
   mode coupled: the RIV twin). Release build: `--input-only`. A FAIL is fixed or reported, never dropped.
5. **Read** with tools_chf: `chf_stage`, `chf_depth` (stage − BOTTOM), `chf_face_flow(ws, i, j)` (+ = i → j;
   "all" for a hydrograph), `chf_budget` (FLW, ZDG …), `exchange_flow(ws, "gwf")` (+ = channel → aquifer),
   `read_grb`. Never `chf_qoutflow` for flows (P8). GWF side: mf6_read `budget_term`, heads as usual.
6. **Report:** the MF6 build used, depths/flows with units, the reference comparison, the exchange with its
   direction in words, every check result, and the EXPERIMENTAL status.

## 4. Hand-offs

- Streams without backwater, leakage, depletion, SFT → sfr-builder. Fixed-stage river → RIV (gwf-builder).
  The aquifer of mode coupled → gwf-builder (its pitfalls apply).
- Overland flow (OLF, DIS2D) → olf-builder (same DFW/ZDG/CDB/exchange code: P1, P12, P13 apply there too).
  CHF transport, MVR to/from CHF, OBS, TS input, PCP/EVP on channels: not covered here; say so.
