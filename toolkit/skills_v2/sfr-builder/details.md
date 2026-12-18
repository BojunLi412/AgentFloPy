# SFR builder: details

Evidence for every pitfall in SKILL.md §2 (same numbers), plus longer notes. Tested on
MF6 6.8.1 / flopy 3.11.0 unless marked mf6io rule.

**Test setup unless stated:** 1-row cross-section, 41 × 25 m cells, K = 10 m/d, 20 m thick
(confined), CHD 10 m both ends; reach 100 m long, rwid 10 m, rgrd 0.001, n 0.035, rtp 11 m,
rbth 1 m, rhk 1 m/d (C = 1000 m²/d), INFLOW 86 400 m³/d; 1 or 5 reaches.

**Template:** `reference/sfr_template.py`, a verified GWF + SFR (+ GWT + SFT) model with five
modes (single, riv, network, depletion, sft), each passing `scripts/check_sfr.py`;
`scripts/selftest.py` runs them all (16 s).

**Units:** m and DAYS. Stream flow in m³/d (m³/s × 86400), Manning n in s/m^(1/3) (the usual
tables) with SFR `time_conversion=86400`, streambed K in m/d, C = rhk·rwid·rlen/rbth in m²/d.

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 Manning's n needs `time_conversion=86400` in a model in days

Without it MF6 reads n as s/m^(1/3) with flow per second: the depth is 86400^0.6 ≈ 920 × too
large. Tested (rhk = 0.001, C = 1 m²/d): depth 244.33 m vs 0.267 m, leakage 242.3 vs 1.25 m³/d
per reach, Normal termination. With C = 1000 the same omission failed to converge (loud, P13),
so do not count on the crash. `UNIT_CONVERSION` is deprecated since 6.4.2 (warning only; 86400
gives identical results). The feet constant 1.486·86400 in a metre model gave depth 0.2104 vs
0.2669 m (−21 %) and leakage 89.70 vs 93.89 m³/d per reach. `time_conversion=86400` alone
equals `time_conversion=86400, length_conversion=1` (identical). MF6 uses the wide-channel
R = d and the mean of reach inflow and outflow: tested depth equals (Q_mean·n/(86400·w·√S))^0.6
to 5 digits (`--manning` check).

### P2 `rtp` is the channel-bottom elevation, not the ground surface or cell top

MF6 stops only when rtp − rbth < cell bottom (P13); rtp above the cell top runs. Tested: rtp 21
m over a cell top of 20 m: leakage 835 vs 94 m³/d per reach; rtp 13 m (2 m too high, e.g. the
DEM value) vs 11 m: 242.0 vs 93.8 m³/d. `check_sfr.py` FAILs rtp > cell top.

### P3 Streambed conductance is C = rhk·rwid·rlen/rbth

Printed in the .lst stage table and in the SFR budget `FLOW-AREA` column: 1000.0 for the setup.
Only rhk/rbth matters: tested rhk 0.5/rbth 1 and rhk 1/rbth 2 both gave 87.404 m³/d. A given
leakance K'/b' (1/d) goes in as rhk = K'/b', rbth = 1; a given conductance per reach as
rhk = C·rbth/(rwid·rlen). Once the head is below the bed bottom (rtp − rbth) leakage is capped
at C·(stage − rbot), as for RIV: tested h = 2.16 m < rbot 10 m, leakage 12.669 = 10 × 1.2669
m³/d, not C·(stage − h) = 91.09.

Equivalent RIV: stage = SFR stage, cond = C, rbot = rtp − rbth (`single` vs `riv` modes; heads
within 1e-7 m, tested max |dh| 9.75e-08 m). The selftest prints "SFR 93.8431 vs RIV 93.8422
m³/d": that 0.0009 m³/d gap is mostly **not** an SFR-vs-RIV difference. It is the two sides of
the SFR exchange differing by the solver tolerance: in the same `single` run the SFR budget
file `GWF` term is −93.8431 m³/d while the GWF model budget `SFR` term is +93.8422 m³/d, and
RIV equals the GWF-side number (93.8422). Compare SFR with RIV on the GWF side
(`budget_term(gwf.cbc, "SFR")` vs `"RIV"`), or expect differences of order the IMS closure.

### P4 `rwid` is the channel width, not the cell width

Tested rwid = 25 m (the cell width) vs 10 m: C 2500 vs 1000 m²/d, depth 0.154 vs 0.267 m,
leakage 89.5 vs 93.9 m³/d per reach (the shallower stage partly cancels the larger C here; it
will not in general).

### P5 `INFLOW` is per reach, added, and it persists

Put it on the headwater reach only. Tested: INFLOW 86 400 on all 5 reaches → outlet 431 444 vs
85 931 m³/d. INFLOW set in period 1 stays on in period 2 even when the period-2 block lists only
`RAINFALL` (tested: 86 400 m³/d in period 2); set `INFLOW 0.0` explicitly to stop it (tested:
0). With no INFLOW at all the stream is dry (P6). `check_sfr.py` prints a NOTE for INFLOW on
non-headwater reaches.

### P6 A dry stream leaks nothing; RIV always leaks

Tested INFLOW = 0, heads 10 m below rtp 11 m: SFR leakage 0, stage file −1e30 (`sfr_stage`
returns nan), OBS `stage` = 11.0 (rtp), `depth` 0; RIV at stage = rtp: 74.07 m³/d per reach
(370.4 total). A losing reach that runs out of water leaks only what arrives: INFLOW 50 m³/d →
leakage 50.0, outflow 0; 5 reaches with INFLOW 250 → reaches 4-5 dry. `check_sfr.py` FAILs dry
reaches unless `--allow-dry`. A fixed-stage river is RIV (gwf-builder): stage fixed whatever the
leakage, never runs dry.

### P7 Reading streamflow: OBS flows out of a reach are negative, include diversions, and flopy does not convert OBS ids

Tested: outlet `downstream-flow` = −85 930.9 m³/d (= `ext-outflow`). At a reach with a 20 000
m³/d diversion (network mode, reach 11), `downstream-flow` **and** `outflow` are both negative
and both include the diversion: `downstream-flow` = −79 423.8 and `outflow` = −79 423.8
(tested), while the main stem continues
with 59 423.8 (`upstream-flow` of the next reach, positive). Only `upstream-flow` is positive.

flopy writes SFR OBS reach ids as given (package data are converted, OBS are not): the 0-based
id 4 meant for the 5th reach silently observed reach 4 (−86 913.4 vs −87 041.6 m³/d); id 0 is
loud (P14). Pass 1-based ids or boundnames (a boundname sums over all its reaches).

Avoiding both traps: `sfr_flow(ws, reach)` reads the SFR budget file and returns the flow
leaving a 1-based reach downstream as a POSITIVE number, including every diversion and, at an
outlet, EXT-OUTFLOW; `sfr_flow(ws, reach, to=m)` gives only the flow into reach m (e.g. the main
stem below a diversion). Given an OBS csv (`column=`), it negates `downstream-flow`, `outflow`
and `ext-outflow` and keeps `upstream-flow`.

### P8 Three sign conventions for the same leakage

| Source | + means | tested (1 losing reach / gaining) |
|---|---|---|
| SFR budget `GWF` term (and the .lst reach table) | stream gains from the aquifer | −93.89 losing, +128.43 gaining |
| OBS `sfr` | stream loses | +93.89 / −128.43 |
| GWF model budget `SFR` term | into the aquifer | +93.84 |
| `sfr_leakage(ws)` (into="stream", default) | aquifer → stream (gaining) | = SFR budget `GWF` |
| `sfr_leakage(ws, into="aquifer")` | stream → aquifer (losing) | = −SFR budget `GWF` |

Leakage = −C·(stage − max(h, rbot)) in the SFR budget: stage > h ⇒ losing. The SFR-side and
GWF-side magnitudes differ by the solver tolerance (single reach: SFR budget −93.8431 vs GWF
budget +93.8422, P3). `check_sfr.py` checks every reach and the GWF-vs-SFR match. Use
`sfr_leakage(ws, reach=None|k|"each", into=...)` and state the direction in words instead of
reasoning about the three file conventions.

### P9 Stream depletion needs a baseline and the right analytical solution

Depletion(t) = (net stream→aquifer leakage(t) − leakage before pumping) / |Q|, so start with a
steady period without pumping. Glover-Balmer ignores the streambed; with one, use Hunt (1999),
λ = rhk·rwid/rbth. Tested (`depletion` mode: T = 200 m²/d, S = 0.01, d = 200 m, λ = 10 m/d,
Q = −500 m³/d, 20 d): max |error| 0.016·Q vs Hunt, 0.096·Q vs Glover (at 2.19 d: model 0.406,
Hunt 0.422, Glover 0.499). Hunt with T +20 % → 0.045·Q, S ×2 → 0.146·Q, λ ×2 → 0.053·Q (all
FAIL at `--dtol 0.03`). Depletion series: `sfr_leakage(ws, time="all", into="aquifer")`. The
domain must reach beyond ~√(4Tt/S) from the well.

### P10 SFT: every silent way to lose stream solute

(a) No SFT: losing-stream water enters the aquifer at C = 0. Tested (C_in = 1, aquifer C 0,
2 d): max aquifer C 0 vs 0.0149 with SFT; 469.08 mass/d missing from the GWT budget.
(b) SFT without an `INFLOW` concentration in `reachperioddata`: inflow enters at C = 0; stream C
0.0003-0.0015 vs 0.9988-0.9941.
(c) An SSM entry for SFR is silently ignored when SFT exists (identical results).
(d) SFR `auxiliary=["CONCENTRATION"]` + SSM entry without SFT leaks at the fixed aux C (same
aquifer C 0.0149 when losing) but has no in-stream mixing or dilution.
(e) A dry reach keeps its SFT `strt` (tested 0.2): ignore its concentration.

Read stream C from the SFT `concentration_filerecord` (`HeadFile(text="CONCENTRATION")`) or SFT
OBS `concentration`. `check_sfr.py --gwt` FAILs (a) and checks mixing C_n·Q_out = Σ Q_i·C_i
(`--mixing`, exact to 2e-16).

### P16 LENGTH_CONVERSION for a model in feet

Tested (`tools/audit_evidence/exp_lak_sfr_units.py`: 10 reaches of 100 m, width 10 m, slope 0.001,
n 0.03, rhk 1e-6, 1 m³/s inflow, steady): metres + days without TIME_CONVERSION gave a reach-5 depth of
222.9 m vs 0.243 m with 86400 (wide-channel Manning 0.243 m, P1); the same model in feet with
TIME_CONVERSION 86400 only: 1.013 ft vs 0.798 ft with LENGTH_CONVERSION 3.28081 (hand Manning with
1.486·86400: 0.798 ft). bench3: sonnet_bare MPK02 omitted TIME_CONVERSION (wrong answer); in EPK07 every
reach had rhk = 0 (concrete-lined), so only the depth was wrong and the outlet flow stayed right. Detect:
`tools/audit_defaults.py` rule lak-sfr-units (FAIL; WARN when every reach has rhk 0).

## Loud pitfalls (MF6 stops with an error; the check script prints the ERROR REPORT)

### P11 Connection sign: + = upstream reach, − = downstream reach

flopy docstring, mf6io rule; the reverse of the usual guess. Reversed: "Reach 1 is connected
to reach 2 but streamflow from reach 1 to reach 2 is not permitted". flopy writes a 0-based −k
as −(k+1), so "reach 0 is downstream" as int −0 is written as +1 (same error); float −0.0
works. Number reaches from the headwaters so reach 0 is never a downstream neighbour.

### P12 `ncon`, `ustrf`, diversions

ncon one too small: "Reach 8 is connected to reach 9 but reach 9 is not connected to reach 8"
(misleading: reach 9's ncon was wrong); one too large: "Could not read variable of type INTEGER
from the following line: '9 -10 5 8'". A diversion-only reach with ustrf 1.0 (or 0.5):
"connected to reach 17 by a diversion but the upstream fraction is not equal to zero" and
"Upstream fractions for reach 11 is not equal to one (2.0)". The diversion target must be a
downstream connection of the diverting reach; the diversion-only reach has `ustrf = 0`.

### P13 Geometry and options

rtp − rbth below the cell bottom: "Reach 1 bed bottom (rtp-rbth = -0.5000) must be greater than
the bottom of cell". `unit_conversion` together with `time_conversion`: "UNIT_CONVERSION
SPECIFIED VALUE ... AND LENGTH_CONVERSION OR TIME_CONVERSION SPECIFIED". Missing Manning
conversion with an ordinary bed: "Simulation convergence failure" (tested INFLOW 86 400 and
1000 m³/d, C = 1000).

### P14 OBS id 0

"SFR reach must be greater than 0 and less than or equal to 5 (specified value is 0)" (flopy
does not add 1, P7).

### P15 SFT linking

SFT without `flow_package_name` and a pname different from the SFR pname: "Could not find flow
package with name SFT-1" (same pname as SFR works without it). Transport from a separate flow
run (FMI): list the SFR budget under the SFR pname,
`packagedata=[("GWFHEAD","gwf.hds"),("GWFBUDGET","gwf.cbc"),("SFR-1","gwf.sfr.cbc")]`; without
it: "Could not find flow package with name SFR-1". An SSM entry for SFR with no SFR auxiliary:
"Auxiliary name cannot be found: CONCENTRATION".

A one-reach SFR prints the warning "has 1 reach(es) with zero connections": harmless.
Always call `run_simulation(silent=True, report=True)` and show the buffer tail on failure.

## Notes

### Checks (`scripts/check_sfr.py`, run by `tools/check_all.py`)

```bash
python skills_v2/tools/check_all.py WS                          # all checks, default options
python scripts/check_sfr.py WS --manning                        # every SFR model
python scripts/check_sfr.py WS --manning --allow-dry            # if drying is expected: report it
python scripts/check_sfr.py WS --depletion Q DIST T S LAMBDA --tmin 0.5   # Hunt; drop LAMBDA for Glover
python scripts/check_sfr.py WS --gwt gwt --sft SFT-1 --mixing   # SFR + SFT (mixing: at steady state)
python scripts/selftest.py --keep /tmp/sfr_selftest             # after changing flopy or MF6
```

The checks: normal termination, GWF/GWT model budgets, Manning time conversion vs TDIS,
mirrored connections, SFR reach and package mass balance (inflow + runoff + rainfall + gwf −
evap − outflow − storage), leakage size and sign per reach vs stage/head, GWF-vs-SFR sign,
rtp ≤ cell top, dry reaches, Manning depth, SFT balance/sign/mixing, depletion. Without the SFR
budget file (or the STAGE file for the leakage, dry-reach and Manning checks) those checks are
[SKIP]ped, not failed. Reaches in CHD cells are left out of the leakage check: MF6 books no leakage
there (q = 0; bench3 HHT05, HPK01, MPK06 had their first/last reach in a CHD column), listed as INFO.
With TDIS UNDEFINED the Manning conversion is an INFO when the factor fits a unit (86400 = days) and
a WARN when there is none.

### Sizing

Manning depth d = (Q·n/(86400·w·√S))^0.6 (template `manning_depth`); check stage = rtp + d
against the aquifer heads to predict gaining vs losing; estimate the leakage
C·(stage − max(h, rbot)) against the inflow: if it is larger, the stream will dry (P6).
Depletion: the domain must reach beyond ~√(4Tt/S) from the well.

### Interpretation notes

State that `icelltype=0` treats the layer as confined and that MF6 SFR stage is steady Manning
unless `storage` is on. Not verified here: LAK, MVR, UZF below the stream, cross-section tables
(`crosssections`, tab6), kinematic-wave `storage`, ATS, SFE.
