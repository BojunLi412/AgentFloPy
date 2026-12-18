# CHF builder (EXPERIMENTAL): details

Evidence for every pitfall in SKILL.md §2 (same numbers), plus longer notes. **Verified on MF6 nightly
6.9.0.dev0+67116fb** (`$MF6_DEVELOP`, default `/opt/agentflopy/envs/mf6-develop/mf6` from `scripts/get_mf6_develop.sh`, installed with flopy's
get-modflow) with flopy 3.11.0, 2026-10-01. The MF6 6.8.1 **release** build (`.bin/mf6`, the default of the other
skills) refuses every CHF model (P10); with it only the input can be checked.

**Template:** `reference/chf_template.py`, modes uniform (`--outlet zdg|cdb|chd`, `--section wide|rect`), wave,
network, coupled (`--regime gaining|losing`); it writes `expected.json` with the analytical references.
`scripts/selftest.py --require-run` (nightly, about 40 s): 8 variants run, checked and read back, 3 reference
self-tests, 12 negative controls; 42 checks PASS. With the release build: input-only path (6 controls), 27 checks PASS.

**Units:** m and DAYS. Flow m³/d (m³/s × 86400); MANNINGSN in s/m^(1/3) with DFW `TIME_CONVERSION 86400`;
ZDG ROUGH = n/86400 and CDB WIDTH × 86400 (P12); BEDLEAK 1/d; CFACT m² with FIXED_CONDUCTANCE, m without.

**Test setup unless stated:** rectangular channel, width 10 m, bed slope 0.001, n 0.035, inflow 1 m³/s
(86 400 m³/d) at cell 1, ZDG outlet at the last cell; cells 100 m.

## Verification per mode (nightly)

| Mode | Reference | Result | check_chf tolerance |
|---|---|---|---|
| uniform (ZDG, no CXS) | wide normal depth 0.2669567 m (R = d) | every cell 0.2669567, max error 1.1e-11; face flow 86 400.0000 | 0.1 % |
| uniform `--section rect` | rect normal depth 0.2726878 m (R = A/P) | cells 10, 25: error 2e-14 | 0.1 % |
| uniform `--outlet cdb` | critical depth 0.100641 m | outlet 0.100653 (0.011 %); cells 10, 25 normal depth (6e-10) | 1 % |
| uniform `--outlet chd` | stage fixed at normal depth | normal depth everywhere | 0.1 % |
| wave | Hayami at 10 km (c 77 821 m/d, D 1.08e7 m²/d) | peak time 4.025 vs 4.019 h (0.2 %); peak rise 0.961 of Hayami; pulse volume 3600.00 vs 3600.00 m³; discrepancy 0.00 % over 2882 tables | 3 % time, 7 % rise |
| network | outlet = 0.6 + 0.4 m³/s | ZDG 86 400.000 (7.6e-14); junction cells balance to ≤ 4e-10; cross-flow A end → B end 7 994.62 m³/d | 0.01 % |
| coupled gaining | Σ C(stage − h); SFR twin; RIV twin | listing −5680.8432 = Σ C(stage − h) (1.4e-9); SFR −5684.5221, RIV −5684.5221 (0.065 %); stages within 0.69 mm of SFR | 1e-5; 0.5 % |
| coupled losing | same | +948.2460 = Σ (4.6e-8); SFR +948.8539 (0.064 %) | same |

## Input specification

flopy 3.11 has no CHF classes and no CHF dfn files. The spec is the IDM definition table compiled into the MF6
binary; the nightly's CHF table is identical to 6.8.1's:

    strings -n 3 MF6 | awk 'length($0) > 200' | grep -E '^(CHF|EXG +CHFGWF)' | tr -s ' '

| File (ftype) | Blocks and records |
|---|---|
| name file | OPTIONS: LIST, PRINT_INPUT, PRINT_FLOWS, SAVE_FLOWS, NEWTON [UNDER_RELAXATION]; PACKAGES: ftype fname pname |
| DISV1D6 | OPTIONS: LENGTH_UNITS, NOGRB, XORIGIN, YORIGIN, ANGROT; DIMENSIONS: NODES, NVERT; GRIDDATA: WIDTH, BOTTOM, IDOMAIN; VERTICES: iv xv yv; CELL1D: icell1d fdc ncvert icvert |
| DFW6 | OPTIONS: CENTRAL_IN_SPACE, LENGTH_CONVERSION, TIME_CONVERSION, SAVE_FLOWS, PRINT_FLOWS, SAVE_VELOCITY, OBS6 FILEIN; GRIDDATA: MANNINGSN, IDCXS |
| CXS6 | DIMENSIONS: NSECTIONS, NPOINTS; PACKAGEDATA: ifno nxspoints; CROSSSECTIONDATA: ifno xfraction height manfraction |
| IC6 / STO6 | GRIDDATA: STRT / PERIOD: STEADY-STATE or TRANSIENT |
| FLW6 / CHD6 / PCP6 / EVP6 | PERIOD: cellid q / head / precipitation / evaporation |
| ZDG6 | PERIOD: cellid idcxs width slope rough |
| CDB6 | PERIOD: cellid idcxs width |
| OC6 | OPTIONS: BUDGET FILEOUT, STAGE FILEOUT, QOUTFLOW FILEOUT; PERIOD: SAVE/PRINT rtype ALL/... |
| CHF6-GWF6 | OPTIONS: PRINT_INPUT, PRINT_FLOWS, FIXED_CONDUCTANCE; DIMENSIONS: NEXG; EXCHANGEDATA: cellidm1 cellidm2 bedleak cfact |

## What MF6 catches (release loader vs nightly run)

| Change | Release 6.8.1 | Nightly |
|---|---|---|
| unknown keyword (DFW `TIME_CONVERSIONX`, `MANNINGS`, OC `HEAD`, CXS `NPOINTX`, exchange `NEXGX`) | rejected | (same loader) |
| array shorter than NODES; `STOX6`; no IC6 / DFW6; CXS rows with 3 values; CXS ifno > NSECTIONS | rejected | rejected |
| DFW TIME_CONVERSION omitted | accepted | **runs**, depth ×482 (P1) |
| junction from two coincident vertex numbers | accepted | crash: `forrtl: error (72): floating overflow`, exit 134, no error report (P2) |
| STRT given as a depth (below BOTTOM) | accepted | convergence failure (P3) |
| ZDG IDCXS 0 on a CXS channel | accepted | **runs**, outlet at the wide depth (P4) |
| CHF in its own IMS solution | accepted | "Two models are connected in a SWF-GWF exchange but they are in different solutions" |
| exchange to GWF column 21 of 20 | accepted | "GWF Cell is outside active grid domain ((1,2,21))" |
| ZDG ROUGH = n; CDB WIDTH = channel width | accepted | convergence failure (P12) |
| no FIXED_CONDUCTANCE with CFACT = w·L | accepted | **runs**, exchange +34 % here (P6) |
| dry channel over a deep water table | accepted | **runs**, stage below the bed, discrepancy −159 % (P13) |

## Silent pitfalls (the run finishes, the answer is wrong)

### P1 Manning's n needs DFW `TIME_CONVERSION 86400` in a model in days

DFW prints "Mannings conversion value calculated from user-provided length_conversion and time_conversion is
86400" when set. Omitted (control `ctrl_no_time_conversion`): Normal termination, depth at cell 10 = 128.70 m
vs 0.267 m (×482). The outlet stays at 0.267 m only because ZDG carries its own converted ROUGH (P12), so the
profile is a 128 m backwater pool rising towards the ×916 (= 86400^0.6) uniform depth. `check_chf` FAILs a
TIME_CONVERSION that does not match TDIS TIME_UNITS and MANNINGSN outside 0.001–1.

### P2 DISV1D cells connect only through a shared vertex NUMBER; all cells at a junction vertex connect

Each CELL1D row is `icell fdc ncvert iv1 iv2`. The grb of the network mode lists cell 10 → (9, 20, 21), cell
20 → (10, 19, 21), cell 21 → (10, 20, 22): every cell at the junction vertex is connected to every other one,
tributary ends included. So tributary A's 51 840 m³/d splits into 43 845.38 to the main stem and 7 994.62
directly into tributary B's end cell; read a tributary's flow upstream of the junction (face 5 → 6 = 51 840.000).
Junction cells balance to ≤ 4e-10. The junction backs water up: tributary A end depth 0.2177 m vs normal
0.1965 m; cell 5 is 0.19665 m (+0.08 %). A junction built from two different vertex numbers at the same x, y
(`ctrl_unshared_junction_vertex`) leaves tributary B blind: the nightly crashed with `forrtl: error (72):
floating overflow` (exit 134, mfsim.lst ends without an error report); `check_chf` FAILs "coincident vertices
are shared". NCVERT 3, FDC outside 0..1 and vertex numbers > NVERT pass the release loader; `check_chf` FAILs
them. Number cells upstream → downstream (`check_chf` WARNs bed rises).

### P3 IC STRT is a stage (elevation), not a depth

Uniform mode (ZDG): starts at depth 0 (STRT = BOTTOM), 0.001, 0.05, 1 and 3 m all converge to 0.26695670 m in
13, 12, 11, 6 and 7 outer iterations. STRT 0.5 m below BOTTOM: convergence failure (100 outer). STRT = the normal
depth 0.267 (a depth typed as a stage, BOTTOM 5–10 m, `ctrl_strt_as_depth`): convergence failure; `check_chf`
FAILs "initial stage >= bottom". Start at BOTTOM + normal depth (template) or at BOTTOM.

### P4 Without CXS the channel is wide (R = d); a CXS with walls gives R = A/P; ZDG/CDB IDCXS must match

Uniform mode with a CHD outlet started 0.5 m and 0.05 m deep converges to 0.2669567 m (the wide depth; rect
would be 0.2726878). A CXS rectangle `(0, 1), (0, 0), (1, 0), (1, 1)` (xfraction, height; manfraction 1) gives
0.2726878 m to 2e-14 (R = A/P); wall height 10 m gives the same; a flat 2-point section `(0, 0), (1, 0)` gives the
wide depth. CROSSSECTIONDATA rows are `ifno xfraction height manfraction` (3 values rejected). xfraction is a
fraction of the DISV1D WIDTH, height is above BOTTOM. ZDG IDCXS 0 on the walled channel (`ctrl_zdg_idcxs_mismatch`):
Normal termination, outlet depth 0.26696 m (the wide value) under a 0.27269 m channel, a drawdown curve
upstream; `check_chf` FAILs ZDG/CDB IDCXS ≠ DFW IDCXS.

### P5 Outlet boundaries: what each one fixes

ZDG (zero depth gradient) holds the outlet at the normal depth of its own WIDTH, SLOPE, ROUGH (P12): 0.26695670 m,
1 outer iteration. CDB holds critical depth: 0.100653 m vs 0.100641 m (0.011 %), 8 outer iterations, with a
drawdown curve (cell 40: 0.266926 m, −0.011 %). CHD fixes the stage (lake, tide). PERIOD rows are read at run
time only (the release loader accepted a ZDG row with 4 of 5 values and FLW on cell 11 of 10); `check_chf`
FAILs short rows, cells out of range and an inflow without an outlet, and WARNs a ZDG width or slope that differs
from the channel. Without any outlet the steady model has nowhere to send the water (the nightly crashed).

### P6 CHF-GWF exchange: one solution, conductance, sign

- One IMS solution: the nightly stops with "Two models are connected in a SWF-GWF exchange but they are in
  different solutions. Models must be in same solution: CHF GWF" (the release loader accepts it).
  `tools_chf.add_chf_to_mfsim` puts CHF on the GWF IMS line, after flopy's `write_simulation`.
- FIXED_CONDUCTANCE: C = BEDLEAK·CFACT. The template uses BEDLEAK 1 /d, CFACT = w·L = 1000 m².
- Without FIXED_CONDUCTANCE: C = BEDLEAK·CFACT·WIDTH. Tested: CFACT 1000 → exchange exactly 10.000 × Σ
  BEDLEAK·CFACT·(h − stage); CFACT = L = 100 → identical to the fixed case (5680.8432). With CFACT = w·L by mistake
  (`ctrl_no_fixed_conductance_area_cfact`): −7631.95 vs −5684.52 m³/d (+34 %, the stage response damps the ×10).
  `check_chf` WARNs CFACT > 1.5 × cell length without FIXED_CONDUCTANCE.
- WIDTH in C = BEDLEAK·CFACT·WIDTH is the WETTED PERIMETER of the cross-section at the current depth (from the
  CXS, banks included), not the bed width (v2.7). A request whose streambed lines the banks too needs that form
  (no FIXED_CONDUCTANCE, CFACT = reach length per cell, a CXS with the banks); FIXED_CONDUCTANCE with w·L keeps
  a bed-only leakance. Step 2b HSW01 (Haiku v2.6.2): FIXED_CONDUCTANCE with CFACT = w·L ignored the banks: net
  channel-to-aquifer volume 49,816 vs 61,155 m³ (−18.5 %).
- Sign: flow into the channel = C·(h − stage), to 5e-8 in every test (gaining +5680.84, losing −948.25 m³/d).
- vs the GWF-only twins: SFR −5684.5221 and RIV at the SFR stage −5684.5221 (gaining), +948.8539 (losing):
  CHF differs by 0.065 % / 0.064 % because its stage includes the exchanged water (max 0.69 mm higher).
- Exchange to GWF column 21 of 20: nightly stops "GWF Cell is outside active grid domain"; `check_chf` FAILs it.

### P7 Flood waves: steady first period, then TRANSIENT; numerical diffusion

Wave mode: base 2 m³/s, triangular pulse to 3 m³/s (1 h up, 1 h down) as 10-min FLW periods, observed at 10 km.
Kinematic celerity at 2.5 m³/s 77 821 m/d (0.90 m/s), D = Q/(2wS) = 125 m²/s. Peak rise as a fraction of the
Hayami rise (peak time within 1 % in all runs; volume through 10 km 3600.00 of 3600 m³; no undershoot):

| dt | dx | DFW weighting | rise / Hayami | run time |
|---|---|---|---|---|
| 2 min | 200 m | default (upstream) | 0.776 | 0.9 s |
| 1 min | 200 m | default | 0.805 | 0.8 s |
| 0.5 min | 200 m | default | 0.820 | 1.4 s |
| 2 min | 100 m | default | 0.828 | 0.6 s |
| 2 min | 200 m | CENTRAL_IN_SPACE | 0.891 | 0.5 s |
| **0.5 min** | **100 m** | **CENTRAL_IN_SPACE** (template) | **0.961** | 2.1 s |
| 0.25 min | 50 m | CENTRAL_IN_SPACE | 0.974 | 6.7 s |

Spatial (upstream) weighting dominates the extra attenuation; the rest is backward-Euler time stepping and the
linearised Hayami reference. `ctrl_wave_coarse_upstream` (2 min, 200 m, default) is FAILed by `--wave` (7 %).
STO: period 1 STEADY-STATE at the base flow, period 2 TRANSIENT (carries over); `check_chf` WARNs FLW that
changes between periods with no TRANSIENT period, and reports the Courant number (template 0.29 at the peak;
above 1 as INFO: DFW is implicit and stable, only a wave peak is smeared, which `--wave` tests).

### P8 Reading CHF output: flopy cannot; QOUTFLOW is the stage

- Budget file records: STORAGE (array), FLOW-JA-FACE, FLW and ZDG/CDB/CHD (records node, node2, q; out < 0).
  FLOW-JA-FACE is + = into cell n from m (cell 1 → 2 stored as −86 400 in row 1); `chf_face_flow` returns
  + = from → to.
- flopy 3.11 `MfGrdFile` raises IndexError on the DISV1D grb; `tools_chf.read_grb` reads it (NCELLS, NJA, BOTM,
  IA, JA, ICELLTYPE, IDOMAIN, VERTICES, CELLX, CELLY, IAVERT, JAVERT).
- The OC QOUTFLOW file holds the STAGE values: identical to the STAGE file at all 1441 saved times of the wave
  mode. Do not read outflow from it; use `chf_face_flow` / `chf_budget`.
- The CHF-GWF exchange is in neither budget file: it is the `FLOW-JA-FACE ... CHF-GWF_1` row of both listing
  files (`exchange_flow`; gwf.lst and chf.lst agree, −5680.8432).
- Stage is an elevation: depth = stage − BOTTOM (`chf_depth`).

### P9 "Accepted by the loader" is not "correct"

15 of 28 tested input errors pass the release loader. On the nightly 4 of the tested errors still run to Normal
termination with a wrong answer (no TIME_CONVERSION, ZDG IDCXS mismatch, CFACT as an area without
FIXED_CONDUCTANCE, a dry channel over a deep water table) and one crashes without an error report (P2).
Always run `check_chf.py`.

### P13 No bottom cap; a dry channel over a deep water table goes below its bed

The exchange stays C·(stage − h) when the water table is below the channel bottom: h 0.39 m and 1.26 m below the
bed → −12 876 and −29 910 m³/d (exactly C(stage − h)); RIV/SFR would cap at C·(stage − bottom) ≈ −5 065 and
−4 685. A dry channel (FLW 0, STRT = BOTTOM) over a water table 2 m down (`ctrl_dry_channel_deep_water_table`):
Normal termination, stage 2.0 m BELOW the bed (the channel "drains" to the water table), CHF budget discrepancy
−158.67 % (FIXED_CONDUCTANCE) or −200 % (without). `check_chf` FAILs the discrepancy and "stage >= bottom" and
WARNs a water table below the bed. Keep perennial flow in a losing channel, or use SFR (verified, capped, dries).

## Loud pitfalls (MF6 stops)

### P10 The MF6 6.8.1 release build refuses CHF; the nightly runs it

Every 6.8.1/6.7.0/6.4.3 binary on this system stops a CHF6 model with "CHF is still under development, install the
nightly build or compile from source with IDEVELOPMODE = 1." The nightly 6.9.0.dev0+67116fb runs CHF, although
`mf6 -dev` also prints "develop version F": use `tools_chf.chf_supported(exe)` (runs a 2-cell model) to tell.
`tools_chf.default_exe()` returns the nightly when it exists. With a release build the template prints
"release-gate: input accepted, CHF NOT RUN", `check_chf --input-only` checks the input, and the selftest checks
the input only (`--require-run` FAILs).

### P11 Loader errors for CHF input

OC saves `STAGE` (and QOUTFLOW), not `HEAD`: "Input file tag not found". DFW and IC are required ("DFW6 Package
must be specified", "Initial Conditions (IC6) must be specified if the Diffusive Wave (DFW) package is used").
CXS rows need ifno first; ifno ≤ NSECTIONS. Array lengths must equal NODES.

### P12 ZDG and CDB ignore DFW TIME_CONVERSION: ROUGH = n / 86400, CDB WIDTH × 86400

With the channel n 0.035 as ZDG ROUGH: convergence failure (100 outer iterations, the outlet cell moved 13 838 m
in the first one, ZDG outflow 9.74e6 vs 86 400 m³/d at the last iterate). ROUGH = 0.035/86400 = 4.0509e-7: 1 outer
iteration, outlet depth 0.26695670 m = normal depth. ZDG WIDTH × 86400 with ROUGH n is equivalent. Package order
in the name file does not matter. CDB (Q = w·d·√(g·d), g = 9.81 unconverted): with the channel width,
convergence failure; with DFW TIME_CONVERSION also omitted it "converged" to a 196.71 m outlet depth (= critical
depth with g in m/s² and Q in m³/d, 196.69 m). WIDTH × 86400 = 864 000: outlet 0.100653 m vs critical 0.100641.
Use `tools_chf.zdg_row` / `cdb_row`; `check_chf` FAILs ROUGH ≠ MANNINGSN/TIME_CONVERSION and WIDTH ≠ channel width
× TIME_CONVERSION (`ctrl_zdg_rough_unconverted`, `ctrl_cdb_width_unconverted`). This contradicts a source reading
(olf-builder details: ZDG Q = …·86400) for this nightly: trust the run.

## Notes

**When CHF instead of SFR.** SFR (sfr-builder) runs on the release build and is verified: Manning stage per reach
from the routed flow (no backwater), leakage capped at the streambed bottom, drying reaches, diversions, SFT
transport. CHF adds backwater (CHD lake/tide outlet, junction backwater: +0.021 m here), flow reversal,
diffusive-wave attenuation, critical-depth outfalls and channel storage, and needs the nightly. Prefer SFR for
leakage/depletion/solute questions, for channels that run dry over a deep water table (P13), and whenever only the
release build may be used. Steady uniform answers of the two agree: CHF vs SFR exchange 0.065 %.

**Solver** (`tools_chf.ims_text`): COMPLEX, BICGSTAB, DBD under-relaxation, outer_dvclose 1e-6 (1e-5 wave); the
coupled mode uses flopy IMS COMPLEX. Steady CHF runs converge in 1–13 outer iterations once P3 and P12 hold.
NEWTON on the CHF name file did not rescue the P12 failure (tested).

**Release-binary evidence kept from the input-only phase:** the loader table above, and the 6.8.1 IDM table
(identical CHF entries to the nightly).
