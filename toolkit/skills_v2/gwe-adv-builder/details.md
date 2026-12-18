# GWE advanced-package builder: details

Evidence for every pitfall in SKILL.md §2. Everything was tested on MF6 6.8.1 / flopy 3.11.0
(Python 3.12). The template `reference/gwe_adv_template.py` has five modes (`sfe`, `mve`, `lke`,
`mwe`, `uze`); each passes `scripts/check_gwe_adv.py` with its analytical option, and
`scripts/selftest.py` runs them all plus four negative controls (28 s on a loaded login node).

**Base cases used below** (all m, d, J, kg, °C; GWE n 0.25, ρs 2650, cs 880, KTW 0.58·86400,
KTS 2.5·86400):
- *stream*: 1 layer, 5 rows × 21 columns (50 × 100 m), SFR in column 11 (5 reaches, rwid 10 m,
  rlen 100 m, rtp 11 m), CHD 13 m at 14 °C on both sides (gaining, ~144 m³/d per reach),
  INFLOW 5000 m³/d at 8 °C, SFE ktf 1.5 W/m/°C over rbthcnd 1 m, 20 d.
- *lake*: 7 × 7 cells of 100 m, 2 layers, lake on the top over 3 × 3 cells (90 000 m², stage
  15 m, bottom 10 m, V = 450 000 m³), bedleak 1e-9 1/d, LAK inflow 5000 m³/d at 25 °C and equal
  withdrawal, lake strt 10 °C, aquifer 10 °C, 180 steps of 1 d.
- *well*: 3 layers (K 10 / 0.001 / 20 m/d, 10 / 12 / 20 °C), 21 × 21 graded grid, MAW r 0.1 m
  screened in layers 1 and 3, −500 m³/d, MWE ktf 1 W/m/°C over fthk 0.1 m, 100 d.
- *column*: 10 stacked 5 m UZF cells (vks 1, θr 0.05, θs 0.35, ε 3.5), water table 7.5 m,
  finf 0.02 m/d at 20 °C into a 10 °C profile, GWE porosity 0.35, 1500 d; GWT + UZT in the
  same simulation.

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 ktf is J/d/m/°C with DAYS (W/m/°C × 86400), like KTW and KTS

SFE/LKE `ktf` (with `rbthcnd`) and MWE `ktf` (with `fthk`) are conductivities in model time
units. Entered in W/m/°C they are 86400× too small, which silently switches the conduction off.
Tested: stream outlet 8.757 vs 8.897 °C (rise over the 8 °C inflow −16 %; STRMBD-COND
3.5e9 J/d of 2.1e11 J/d through the outlet). Lake with lakebed ktf 1.5 W/m/°C over 1 m:
22.947 °C at 180 d with ktf = 1.5 (same as ktf = 0: 22.9475) vs 20.692 °C with 1.5·86400
(LAKEBED-COND −5.34e10 J/d; the cell under the lake 16.12 instead of 10.00 °C).
Detect: `check_gwe_adv.py` FAILs 0 < ktf < 1000 under DAYS (selftest control `ctrl_ktf_watts`);
the analytical checks cannot, they recompute with the same ktf.

### P2 Every inflow to a feature needs its temperature; unset = 0 °C

The feature package's period data set the temperature of each water inflow: SFE `INFLOW`,
`RAINFALL`, `RUNOFF`; LKE `EXT-INFLOW` (the LAK `inflow`), `RAINFALL`, `RUNOFF`; MWE `RATE` (an
injecting well); UZE `INFILTRATION`. Nothing is inherited from GWE IC or SSM. Tested, all with
Normal termination and 0 % discrepancy:

| inflow left unset | result | correct |
|---|---|---|
| SFE INFLOW 5000 m³/d (8 °C) | stream outlet 2.09 °C | 8.90 °C |
| LKE EXT-INFLOW 5000 m³/d (25 °C) | lake 1.37 °C at 180 d (falls from 10) | 22.95 °C |
| LKE RAINFALL 3 mm/d (25 °C) | lake 22.03 °C at 180 d | 23.16 °C |
| MWE injection +500 m³/d (30 °C) | layer-3 well cell 0.35 °C | 29.31 °C |
| UZE INFILTRATION 0.02 m/d (20 °C) | layer 5 of the column 0.26 °C at 1500 d | 19.74 °C |

A pumping well needs no `RATE` temperature (water leaves at the well temperature). Detect:
check 4 lists every feature whose flow-budget inflow is > 0 with no temperature set
(control `ctrl_no_inflow_temp`); the bounds check also FAILs (0 °C is outside the sources).

### P3 The feature `strt` is the feature's own initial temperature

GWE `ic` sets only the aquifer cells. SFE/LKE/MWE packagedata `strt` is the reach / lake / well
initial temperature. Tested (lake): strt 0 with GWE ic 10 °C → 0.27, 7.05, 15.75 °C at 1, 30,
90 d instead of 10.16, 14.23, 19.45 °C (the tank analytic for T0 = 0 reproduces 7.09 at 30 d,
so the lake really started at 0). For small features it hardly matters: a reach (~100 m³,
residence 0.02 d) forgets strt within one step. UZE `strt` is ignored in practice: UZE is held
equal to its host GWE cell (P5), so strt 0 vs 10 gave identical heat-front times (87.8, 538.1,
1167.4 d at layers 1, 5, 10); set the GWE `ic` instead.

### P4 Without SFE/LKE/MWE/UZE, water from SFR/LAK/MAW/UZF enters the aquifer at 0 °C

These flow packages are not in SSM by default; with no GWE feature package and no SSM entry
the water they put into the aquifer carries 0 °C. Tested:
- losing stream (CHD 10 m, 78 m³/d per reach, INFLOW at 25 °C), 20 d: the aquifer cools to
  13.68 °C under the stream without SFE, and warms to 14.35 °C with SFE;
- idle MAW (rate 0) as a conduit L1 → L3 (184.2 m³/d): layer-3 well cell 0.03 °C without MWE vs
  10.14 °C with MWE;
- UZF recharge without UZE: water-table cell 0.98 °C at 1500 d vs 18.11 °C (control
  `ctrl_uzf_without_uze`: 1.005 vs 18.045 °C).

Pumping only is safe: a MAW that only extracts gave the same flow-weighted temperature from the
GWE budget without MWE (12.9289 °C) as MWE (12.9288 °C; the 1e-4 is wellbore conduction).
Detect: check 3 FAILs any SFR/LAK/MAW/UZF that puts water into the aquifer with neither a
feature package nor an SSM entry.

### P5 The feature temperature is not in gwe.ucn (except UZE); save it explicitly

`gwe.ucn` holds cell temperatures. Tested: stream reach 1 8.20 °C vs the cell under it 13.95 °C;
lake 22.95 °C vs the cell under it 10.00 °C. Read features from the package output:
`temperature_filerecord` (binary, text TEMPERATURE, one value per feature) and
`budget_filerecord` (energy terms); without them the feature temperature exists only in the
.lst (`print_temperature`). UZE is the exception: its temperature is forced equal to the host
cell (max |T_UZE − T_cell| = 9e-14 °C), so gwe.ucn is the unsaturated-zone temperature.
Readers: `feature_temperature`, `feature_energy` (skills_v2/tools/mf6_read.py; re-exported by
scripts/tools_gwe_adv.py); the MWE pumped temperature is also `mf6_read.pumped_concentration(ws, "MAW-1")`
(identical to 1e-9).

### P6 Evaporation removes latent heat, and nothing puts heat back

SFE/LKE EVAPORATION energy = ρw · L · Q_evap (the evaporated water's sensible heat stays). MF6
6.8.1 uses L = 2.4535e6 J/kg when EST `latent_heat_vaporization` is not given (the .lst says
"Latent heat of vaporization of the water has been set to: 2.453500E+06"). There is no
radiation or sensible-heat exchange with the air (P14). Tested (lake, evaporation 3 mm/d =
270 m³/d, withdrawal lowered by 270 m³/d so the volume stays 450 000 m³): EVAPORATION
−6.62e11 J/d vs the inflow's 5.23e11 J/d; the lake cooled to −0.39 °C at 90 d and −4.45 °C at
180 d (no evaporation 22.97 °C; GWE has no freezing). L = 1e-30 instead: 23.93 °C (the sensible
heat of the evaporated water stays and concentrates). A real
lake gets that energy back from radiation, so for evaporating features either hold the observed
temperature (`status CONSTANT`) or state that the result is a lower bound. Detect: the bounds
check FAILs (below every source temperature; control `ctrl_lake_evaporation`: −4.445 °C) and
check 5 prints the evaporation energy.

### P7 Conduction is ktf · FLOW-AREA / thickness; the feature stores heat only in its water

Conductance C = ktf · A / rbthcnd (SFE, LKE) or ktf · A / fthk (MWE), A = the FLOW-AREA aux of the
flow package's GWF budget term: SFR rwid · rlen (1000 m² for a 10 × 100 m reach, whatever the
depth), LAK the connection area (90 000 m² for 9 vertical connections), MAW 2π r_w · screen
length (6.283 m² per 10 m screen at r 0.1 m). rbthcnd is a separate input, not the SFR `rbth`,
and conduction runs even when the bed leaks no water (bedleak 1e-9 in the lake case). A lakebed
is not negligible: C = 1.17e10 J/d/°C vs ρcQ = 2.09e10 J/d/°C of the inflow (lake −2.26 °C at
180 d, P1). The feature's own heat capacity is its water only (ρw cw V; no bed storage): the
lake tank with V = 450 000 m³ of water matched the analytic solution to 0.2 %. Set ktf = 0 to
switch conduction off (rbthcnd must stay > 0, P13). `--mixing` and `--pumped` recompute C from
these inputs and matched to 3e-6 °C and 1e-6 °C.

### P8 UZE heat front: only the mobile water (θ − θr) and the solids store heat

UZE is the host GWE cell (P5); in a dry cell GWE stores heat in the solids ((1 − n) ρs cs) and
UZE adds the UZF water, which excludes the residual water θr (UZT excludes it too: solute rides
the wetting front, uzf-builder P13). Heat-front speed
v_h = finf ρw cw / ((θ_eq − θr) ρw cw + (1 − n) ρs cs). Tested (column, finf 0.02, θ_eq 0.1481):
v_h = 0.04343 m/d (t50 every 115.1 d per 5 m cell) vs 0.04344 predicted with θ − θr, 0.03919
with the total θ (+10.8 % faster than a model with residual water would give). UZT solute front
0.2000 m/d (wetting front finf/(θ − θr) = 0.2039); heat/solute ratio 4.605 vs R_uze =
1 + (1 − n) ρs cs / ((θ − θr) ρw cw) = 4.693 (UZT t50 resolved to the 5 d step). Conduction
through the dry cells works (KTS): with KTW/KTS on, t50 at layer 1 88 d vs 77 d without, the
fitted speed unchanged (0.04343). Use θ − θr for arrival times; say that residual water is not
counted. `--front` checks the speed (0.0 % in the template).

### P9 The UZE budget file's THERMAL-EQUIL record does not close per cell

MF6 6.8.1 writes THERMAL-EQUIL of UZE cell k from the k-th FLOW-JA-FACE list entry instead of
cell k's own terms. Tested (column, step 100): cell 2 terms FLOW-JA-FACE +64 522, STORAGE
−11 427 J/d need THERMAL-EQUIL −53 095, the file says −1 617 004 (= −(1 628 431 − 11 427), the
second FJF entry); the cells alternate in sign and the per-cell sums are off by 1.00 of the
throughput below the top cell (the top cell closes). The GWE model budget is 0 % and the front
speed exact, so the energy is right, only this record is wrong. Do not report per-cell UZE
energy balances from it; `check_gwe_adv.py` downgrades this check to WARN for UZE.

### P15 SFE starts the first time step from an empty channel (strt ignored in step 1)

Found while registering check_gwe_adv in check_all (mvr-builder mode mve, MF6 6.8.1). From the SFE
STORAGE term, the SFR reach volume (SFR budget STORAGE record, VOLUME column) and the reach
temperatures, the previous volume SFE used is V0 = (V1·T1 + STORAGE·Δt/(ρc)) / T0: exactly 0.000 ×
V1 in the first time step and 1.000 × V1 afterwards, in three runs (mvr mve, gwe-adv sfe and mve).
So the energy of the water in the channel at `strt` is not counted in step 1 and the reach
temperature is T1 = Σ ρcQ_in T_in / (ρcQ_out + ρcV1/Δt): biased toward 0 °C by V1/(Q_out Δt).
mvr mve (Δt 2 d, sources 10 and 20 °C, strt 10): step-1 reach temperatures down to 9.603 °C, below
every source; from step 2 on 11.45-20 °C. gwe-adv sfe (Δt 0.5 d, strt 14): step-1 minimum 8.052 °C.
Steady mixing is unaffected after the first step. Detect: check_gwe_adv judges SFE bounds from the
second saved time and WARNs "first time step within [..]" when step 1 is outside them. Avoid: a
short first period (or step) that you do not report, and never read a step-1 SFE temperature as a
result. LKE (LAK has lake storage) starts from its volume (strt matters, P3).

## Loud pitfalls (MF6 stops with an error)

### P10 flow_package_name must be the pname of the flow package

Tested: `flow_package_name="SFR-2"` → "Could not find flow package with name SFR-2."; omitted
with the SFE pname "SFE-1" → "Could not find flow package with name SFE-1." (without the option
the feature package's own pname must equal the flow pname: pname "SFR-1" ran). Same for
LKE → LAK, MWE → MAW, UZE → UZF.

### P11 With FMI, list the feature's flow budget file in FMI packagedata

GWE reading flow from an earlier run needs `("SFR-1", "gwf.sfr.cbc")` next to GWFBUDGET and
GWFHEAD. Without it: "Could not find flow package with name SFR-1." With it the stream
temperatures equalled the coupled run exactly (max |ΔT| = 0.0). GWF NPF needs `save_saturation`
(gwe-builder P17).

### P12 MVR in GWF needs MVE in GWE

Tested (well pumping 2000 m³/d to reach 1 through MVR): no MVE → "GWF water mover is active but
the GWT MVT package has not been specified. activate GWT MVT package." (the text says GWT/MVT
for a GWE model). With `ModflowGwemve`: FROM-MVR = 1.17152e11 J/d = 2000 · 4.184e6 · 14.0 (the
provider cell temperature), reach 1 9.757 vs 8.202 °C without the pumped water; `--mixing`
passes to 7e-7 °C.

### P13 rbthcnd / fthk must be > 0

fthk 0 → "****ERROR. Specified thickness used for thermal conduction MUST BE > 0 else divide by
zero error occurs". To remove conduction set ktf = 0 and keep the thickness positive.

### P14 No atmospheric heat exchange in LKE/SFE (MF6 6.8.1)

The period keywords are STATUS, TEMPERATURE, RAINFALL, EVAPORATION, RUNOFF, INFLOW / EXT-INFLOW,
AUXILIARY (LKE also WITHDRAWAL via LAK). Tested: `1 SHORTWAVE 200.0` in the LKE period block →
"Unknown LKE data keyword: SHORTWAVE." No shortwave, longwave, sensible heat or wind terms; only
the latent heat of evaporation (P6). Workarounds: `status CONSTANT` + `temperature` (observed
lake/stream temperature, a time series if it varies; tested: lake held at 18.000 °C, conducting
heat into the aquifer, cell under it 15.69 °C at 180 d), or state that the lake is a mixed tank
without atmospheric exchange.

Always `run_simulation(silent=True, report=True)` and print the buffer tail on failure.

## Notes

### Feature package quick reference (flopy 3.11)

| GWE package | flow | packagedata | period keywords (temperature of ...) | conduction term |
|---|---|---|---|---|
| `ModflowGwesfe` | SFR | rno, strt, ktf, rbthcnd | INFLOW, RAINFALL, RUNOFF, STATUS, TEMPERATURE | STRMBD-COND |
| `ModflowGwelke` | LAK | lakeno, strt, ktf, rbthcnd | EXT-INFLOW, RAINFALL, RUNOFF, STATUS, TEMPERATURE | LAKEBED-COND |
| `ModflowGwemwe` | MAW | mawno, strt, ktf, fthk | RATE (injection), STATUS, TEMPERATURE | WELLBORE-COND |
| `ModflowGweuze` | UZF | ifno, strt | INFILTRATION, UZET, STATUS, TEMPERATURE | none (THERMAL-EQUIL with the cell) |
| `ModflowGwemve` | MVR | (options only) | | |

flopy numbers features from 0 in input; files, messages and readers use 1-based numbers.
Feature budget signs: + = into the feature (GWF > 0: aquifer → feature). The GWE model budget
term (e.g. `SFE`, `LKE`) is the aquifer side.

### Sizing

- Stream: residence rlen·A_x/Q is minutes; steady mixing holds after a few steps. Warming by
  groundwater ≈ Σ q_gw (T_gw − T) / Q_stream per reach, plus C (T_cell − T) / (ρc Q).
- Lake: τ = V/Q (90 d here); approach e^(−t/τ); implicit Euler with Δt = τ/90 was 0.2 % off the
  exponential (0.03 °C of 15).
- Well: pumped T = Σ q_i T_i / Σ q_i over inflowing connections (+ conduction, ~1e-2 °C here).
- UZE: heat front v_h (P8) is ~4.7 × slower than the solute/wetting front for finf 0.02 m/d;
  conduction length 2√(κt) with κ ≈ k_bulk/(ρc)_bulk can exceed the advected distance for small
  finf (finf 0.002 m/d: v_h ≈ 0.005 m/d vs √(4κt) tens of m): then report conduction-dominated.

### Analytical check commands and template results

```bash
python skills_v2/gwe-adv-builder/scripts/check_gwe_adv.py WS                       # always (check_all runs it)
python skills_v2/gwe-adv-builder/scripts/check_gwe_adv.py WS --mixing              # SFE steady (sfe 3.3e-6 C, mve 6.8e-7 C)
python skills_v2/gwe-adv-builder/scripts/check_gwe_adv.py WS --tank 25             # LKE closed tank (0.0305 C of 15, 0.2 %)
python skills_v2/gwe-adv-builder/scripts/check_gwe_adv.py WS --pumped              # MWE (12.92880 vs 12.92880; plain mean 12.91449)
python skills_v2/gwe-adv-builder/scripts/check_gwe_adv.py WS --front 10 20 --gwt gwt   # UZE (0.04343 vs 0.04344 m/d)
```

The analytical checks read ktf, strt and inflow temperatures from the written files, so they
confirm self-consistency, not the unit conversion or a forgotten inflow temperature: only the
unit check (P1), the inflow-temperature check (P2), the feature-package check (P4) and the bounds
check (P2, P6) catch those. `--tank` FAILs a lake that exchanges water or heat with the aquifer
(> 1 % of the inflow energy) or whose volume changes > 1 %: then rely on checks 2 and 5.
