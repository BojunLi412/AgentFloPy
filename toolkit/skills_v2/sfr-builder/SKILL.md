---
name: sfr-builder
description: Build, run and check MODFLOW 6 streamflow routing (SFR) in FloPy — streams whose stage follows their flow (Manning), gaining/losing streams that can go dry, tributary networks with confluences and diversions, streamflow at an outlet, stream depletion by a pumping well — and its GWT counterpart SFT for solute carried by stream water. Needs a GWF model (gwf-builder); a fixed-stage river is RIV (gwf-builder), plume transport in the aquifer is gwt-builder.
---

# SFR builder

Template `reference/sfr_template.py` (MF6 6.8.1, flopy 3.11.0): GWF + SFR (+ GWT + SFT), modes
single, riv, network, depletion, sft; each passes `scripts/check_sfr.py`, `scripts/selftest.py`
runs them all (16 s). Build the aquifer by gwf-builder first; its pitfalls still apply.
Evidence, test setup and sign tables: `details.md`.

**Units:** m and d. Flow m³/d (m³/s × 86400); Manning n in s/m^(1/3) with SFR
`time_conversion=86400`; streambed K m/d; C = rhk·rwid·rlen/rbth in m²/d.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "river at stage 9 m", "stage fixed", no flow given | `RIV` (gwf-builder) | stage fixed whatever the leakage; never dry (P6) |
| "stream with 1 m³/s", "stage from Manning", "can it dry up", "flow at the outlet" | `SFR`, `INFLOW` on the headwater reach, `time_conversion=86400` | P1, P5; outlet flow per P7 |
| "gaining / losing stream", "baseflow" | `SFR`; `sfr_leakage` | P8 signs; P3 streambed; P2 rtp = channel bottom |
| "tributaries join", "confluence", "diversion" | `connectiondata` (+ upstream, − downstream), `ustrf`, `ndv` + `diversions` + period `DIVERSION` | P11, P12; diversion-only reach `ustrf = 0` |
| "stream depletion by a well" | `SFR` + `WEL` + `STO`: steady period without pumping, then transient | P9; Hunt (1999) with a streambed, Glover-Balmer without |
| "salt/nitrate in the stream", "dilution by baseflow" | GWT + `SFT` (`flow_package_name` = SFR pname, `INFLOW` C per reach) | P10, P15; SFR not in SSM |
| geometry, n, width, bed K/thickness or inflow not stated | **ask** | never invent a conductance or inflow |
| lakes, MVR-routed canals, UZF below the stream | LAK / MVR / UZF | outside the verified template: say so |
| thin top layers under a creek | the layer under each reach holds the whole streambed (rtp .. rtp - rbth): one thicker top layer, or reaches in the right layer | rtp above the cell top FAILs check_sfr (step 2b HPK02: depletion -5.6 %) |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0 unless mf6io rule; evidence in details.md)

- **P1 Silent. Manning's n needs `time_conversion=86400` in a model in days.** Without it depth 244.33 vs 0.267 m (86400^0.6 ≈ 920×); feet constant −21 % depth (details.md P1).
- **P2 Silent. `rtp` is the channel-bottom elevation, not the DEM or cell top.** rtp 2 m too high: leakage 242.0 vs 93.8 m³/d; check_sfr FAILs rtp > cell top (details.md P2).
- **P3 Silent. Streambed C = rhk·rwid·rlen/rbth; leakage capped at C·(stage − rbot).** Only rhk/rbth matters (87.404 both); SFR-vs-RIV gap is solver tolerance: −93.8431 vs +93.8422 (details.md P3).
- **P4 Silent. `rwid` is the channel width, not the cell width.** 25 vs 10 m: C 2500 vs 1000 m²/d, depth 0.154 vs 0.267 m (details.md P4).
- **P5 Silent. `INFLOW` is per reach, added, and persists into later periods.** On all 5 reaches: outlet 431 444 vs 85 931 m³/d; set `INFLOW 0.0` to stop it (details.md P5).
- **P6 Silent. A dry stream leaks nothing; RIV always leaks.** INFLOW 0: SFR 0 vs RIV 74.07 m³/d per reach; OBS `stage` of a dry reach = rtp (details.md P6).
- **P7 Silent. OBS `downstream-flow`, `outflow`, `ext-outflow` are negative and include diversions; flopy does not convert OBS ids.** Reach 11 `outflow` −79 423.8 incl. the diversion; use `sfr_flow` (details.md P7).
- **P8 Silent. Three sign conventions for the same leakage.** SFR `GWF` −93.89 (losing), OBS `sfr` +93.89, GWF `SFR` +93.84; use `sfr_leakage(into=...)` (details.md P8).
- **P9 Silent. Stream depletion needs a no-pumping baseline and Hunt when there is a streambed.** Max error 0.016·Q vs Hunt, 0.096·Q vs Glover (details.md P9).
- **P10 Silent. SFT: no SFT, no INFLOW C, SSM for SFR, aux-only, dry-reach strt all lose solute.** No SFT: aquifer C 0 vs 0.0149, 469.08 mass/d missing (details.md P10).
- **P16 Silent. A model in feet also needs `length_conversion=3.28081`.** MF6 ignores the DIS LENGTH_UNITS label: with `time_conversion=86400` only, the depth was 1.013 vs 0.798 ft (+27 %, hand Manning 0.798); audit FAILs the mismatch (details.md P16).
- **P11 Loud. Connection sign: + = upstream reach, − = downstream reach.** Reversed: "streamflow from reach 1 to reach 2 is not permitted"; int −0 is written as +1 (details.md P11).
- **P12 Loud. `ncon`, `ustrf` and diversions must be consistent.** Misleading "reach 9 is not connected to reach 8"; diversion-only reach needs ustrf 0 (details.md P12).
- **P13 Loud. Bed bottom below the cell bottom, unit_conversion + time_conversion, or no Manning conversion with an ordinary bed.** "must be greater than the bottom of cell"; convergence failure (details.md P13).
- **P14 Loud. OBS reach id 0.** "SFR reach must be greater than 0" (flopy does not add 1, P7) (details.md P14).
- **P15 Loud. SFT linking: `flow_package_name`, FMI packagedata for the SFR budget, SSM aux.** "Could not find flow package with name SFR-1" (details.md P15).

A one-reach SFR warns "has 1 reach(es) with zero connections": harmless. Run with
`run_simulation(silent=True, report=True)` and show the buffer tail on failure.

## 3. Workflow

1. **Restate** in one block: the aquifer (gwf-builder), then each stream: reaches and cells,
   rlen, rwid (P4), rgrd, rtp as channel bottom (P2), rbth and rhk or the given conductance /
   leakance converted (P3), n with `time_conversion=86400` (P1), INFLOW in m³/d and on which
   reach (P5), topology with confluences and diversions (P11, P12), requested output. m and d.
2. **Size:** Manning depth d = (Q·n/(86400·w·√S))^0.6 (template `manning_depth`); compare
   stage = rtp + d with the heads (gaining vs losing); if C·(stage − max(h, rbot)) exceeds the
   inflow the stream dries (P6). Depletion: domain beyond ~√(4Tt/S) from the well.
3. **Copy the template** with the mode that fits (single, riv, network, depletion, sft). Number
   reaches from the headwaters, build connections with `conn_linear`, add confluences /
   diversions explicitly, save the SFR budget and stage files, use 1-based OBS ids, keep the
   `PITFALL` comments that apply.
4. **Check:** `python skills_v2/tools/check_all.py WS` (runs check_sfr, with `--gwt/--sft` when
   coupled), plus the options that fit: `--pass sfr:--manning` (rectangular channels),
   `--pass sfr:--mixing` (steady SFT), `--pass "sfr:--depletion Q DIST T S [LAMBDA] --tmin 0.5"`
   (Hunt; no LAMBDA = Glover), `--pass sfr:--allow-dry` only when drying is expected. A FAIL is
   fixed or reported, never dropped.
5. **Read** with `skills_v2/tools/mf6_read.py` (reach numbers 1-based): `sfr_flow(ws, reach,
   to=None)` (flow leaving a reach, **positive**, incl. diversions; `to=m` one branch),
   `sfr_stage(ws, reach)` (dry → nan), `sfr_leakage(ws, reach=None|k|"each", into="stream")`
   (+ = aquifer → stream, gaining; `into="aquifer"`: + = stream → aquifer, losing),
   `budget_term(gwf.cbc, "SFR")` (+ = into the aquifer). Stream C: SFT concentration file.
6. **Report:** outlet flow (positive), leakage per reach with its direction in words ("the
   stream loses 94 m³/d to the aquifer"), dry reaches, the SFR balance, depletion fraction vs
   time, stream C, the check results; state that `icelltype=0` is confined and SFR stage is
   steady Manning unless `storage` is on.

## 4. Hand-offs

- Aquifer heads, wells, RIV/DRN/GHB → gwf-builder. Plumes in the aquifer → gwt-builder (SFT
  handles only the stream side). Heat in streams (SFE) → gwe-builder, outside this template.
- Lakes → lak-builder (only its LAK → MVR → SFR outlet route was tested). MVR, UZF below the
  stream, cross-section tables, kinematic-wave `storage`, ATS: not verified here; say so.
