# Reactive builder: details

Evidence for every pitfall in SKILL.md §2 (same numbers), plus the derivations and longer notes. All
tested on MF6 6.8.1 / flopy 3.11.0.

**Template:** `reference/reactive_template.py`, eight modes, each passing `scripts/check_reactive.py` with
the analytical option that fits; `scripts/selftest.py` runs them all, thirteen negative controls
(`--variant`, the check must FAIL), one loud control (MF6 must stop) and the reader tests of
`tools_reactive.py`.

**Units:** m, d, g, kg of solid. C in g/m³ (= mg/L), ρb in kg/m³, Kd in m³/kg (0.1 L/kg = 1e-4 m³/kg),
sorbed S in g/kg, first-order rates in 1/d, zero-order `decay` in g/m³/d (per volume of WATER),
zero-order `decay_sorbed` in g/kg/d (per mass of SOLID).

**Column setup (modes linear, decay_both, decay_aq, freundlich):** 100 cells × 0.1 m, 1 m² section,
confined, WEL inflow 0.1 m³/d at C0 = 1 in column 0 (flux inlet, aux + SSM), CHD outlet; θ = 0.25,
ρs = 2650 → ρb = (1 − θ)ρs = 1987.5 kg/m³; Kd = 1e-4 m³/kg → ρbKd = 0.19875, R = 1.795; α_L = 0.1 m
(grid Pe 1), TVD; Δt = 0.1 d (Courant 0.4); t½ = 20 d → λ = 0.034657 1/d; observation x = 5.05 m.
Freundlich: Kf = 1e-4, n = 0.5 (S = Kf C^n; the same retardation as linear at C0 = 1).
**Batch setup (zero, langmuir, chain):** closed cells of 1 m³ (CHD in every cell, no flow), same θ, ρb.

## Results of the modes (analytical references in tools_reactive.py)

| mode | MF6 | reference | check |
|---|---|---|---|
| linear | t50(5.05 m) 22.703 d | flux-inlet solution with R: 22.67 d (x R/v = 22.66) | `--column 5 1`: NRMSE 0.60 % (0.50 % at 1.05 m, 0.65 % at 8.05 m) |
| decay_both | C(5.05 m, 100 d) 0.4545 | 0.4544 (with dispersion); 0.4559 = exp(−λRx/v) | `--column` 0.21 %, `--steady` max 0.39 % |
| decay_aq | C(5.05 m, 100 d) 0.6425, t50 26.13 d | 0.6425; 0.6456 = exp(−λx/v) | `--column` 0.30 %, `--steady` 0.23 % |
| freundlich | front speed 0.22364 m/d, width 1.261 m at 36 d | u = 0.22284 m/d, traveling-wave width 1.169 m | `--front 1`: NRMSE 0.64 %, width +8 %, speed +0.4 % |
| zero | C(10 d) 0.5000 / 0.7214 / 0 / 1.1114 | max(0, C0 − (θγ + ρbγs)t/(θ + ρbKd)) | `--batch` worst NRMSE 0.18 % (the cell that hits 0) |
| langmuir | C(10 d) 1.8456, C(40 d) 82.3842 | quadratic of θC + ρb S(C) = Ṁt/V: 1.8456, 82.3842 | `--batch` 0.000 % |
| chain, chain_api | C_B peak 0.73463 at 24 d | Bateman 0.74157 at 23.8 d; discrete backward Euler: 7.8e-8 | `--chain parent --yield 1` NRMSE 0.75 % |

Every mode: total mass balance (aqueous + sorbed + decayed = input) within 0.006 %, budget 0.00-0.03 %.
Front width (C/C0 0.1 to 0.9) at 12 / 24 / 36 d: linear 1.96 / 2.78 / 3.42 m (grows as √t), Freundlich
1.07 / 1.21 / 1.26 m (constant: self-sharpening; traveling wave 1.169 m, fine grid Δx = Δt = 0.025: 1.167 m).

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 ρb·Kd must be dimensionless

MF6 multiplies `bulk_density` by `distcoef` without units. kg/m³ goes with m³/kg (or g/cm³ with L/kg =
mL/g). Tested (variant `kd_lkg`, Kd = 0.1 L/kg typed as 0.1 into the kg/m³ model): R = 795.0 instead of
1.795, C(5.05 m, 60 d) = 0.0000 instead of 1.0000 (t50 22.70 d: the front never arrives). The opposite
mix, ρb = 1.9875 g/cm³ with Kd in m³/kg: R = 1.0008, t50 12.68 instead of 22.70 d. The concentration
unit does not matter for a LINEAR isotherm: C in µg/L (C0 = 1000) gave the same t50 22.703 d (mg/L and
g/m³ are the same number). Detect: `--kd KD --rhob RHOB` in m³/kg and kg/m³.

### P2 bulk_density is the dry bulk density (1 − n)ρs, not the grain density

Tested (variant `particle_density`, 2650 instead of 1987.5): R = 2.06 vs 1.795, t50(5.05 m) 26.047 vs
22.703 d (+14.7 %). Detect: `--rhob`.

### P3 Nonlinear isotherm constants carry the units of C and S

Freundlich Kf has units (S unit)/(C unit)^n and Langmuir KL is 1/(C unit), SBAR the S unit (g/kg when
ρb is kg/m³ and C is g/m³). Tested: Freundlich with C in µg/L (C0 = 1000) and Kf taken from a mg/L fit:
t50 12.957 vs 22.633 d (front speed u 0.390 vs 0.223 m/d); with Kf × 1000^(1−n) = 31.6 Kf the run
reproduces t50 22.633 d exactly. Langmuir capacity 10 mg/kg typed as 10 (variant `sbar_mgkg`, should be
0.01 g/kg): C(10 d) 0.0010 vs 1.8456 g/m³, C(40 d) 0.0040 vs 82.38 (1000× the capacity). Detect: `--sp2`.

### P4 sp2 means the Freundlich EXPONENT but the Langmuir CAPACITY

MF6 (verified against the sorbate file, max relative difference 0 / 5e-6 / 0): linear S = distcoef·C;
Freundlich S = distcoef·C^sp2; Langmuir S = distcoef·sp2·C/(1 + distcoef·C), so distcoef = KL and
sp2 = SBAR. Tested (variant `sp2_swap`, KL and SBAR exchanged): C(10 d) 0.9911 vs 1.8456, C(40 d)
4.0826 vs 82.384 g/m³. check_reactive WARNs a Freundlich sp2 outside (0, 1). Detect: `--kd --sp2`.

### P5 decay acts on the aqueous phase only; decay_sorbed is the sorbed phase

Steady 1D column (flux inlet, first-order loss per bulk volume k = λθ + λs ρbKd):
θD C'' − q C' − k C = 0 → C = C0 q/(q − θD r) e^(rx), r = (q − √(q² + 4θD k))/(2θD).
Without dispersion C = C0 exp(−k x/q) = C0 exp(−(λ + λs ρbKd/θ) x/v). So:

- both phases decay (radioactive, λs = λ): C = C0 exp(−λ R x/v), the form usually quoted;
- dissolved phase only (λs = 0): C = C0 exp(−λ x/v): **R drops out** of the steady profile. Sorption
  delays the arrival (t50 26.13 vs 22.70 d without decay) but the solute spends the same time dissolved.

Tested at x = 5.05 m, 100 d: both 0.4545 (analytical 0.4544), aqueous only 0.6425 (0.6425), +41 %.
In a batch (λ = 0.1, Δt = 1 d): both phases C(1 d) = 0.9091 = 1/(1 + λΔt); aqueous only 0.9474 (effective
rate λθ/(θ + ρbKd)). check_reactive reports an INFO "sorbed phase does not decay" when decay_sorbed = 0 with
decay > 0 and Kd > 0 (aqueous-only biodegradation is a legitimate choice: bench MTR05, "acts only on ammonium
in solution", was correct with it). Detect: `--lam LAM LAMS`.

### P6 MF6 wants the rate constant λ = ln 2 / t½

Tested (variant `inv_halflife`, λ = 1/t½ = 0.05 instead of 0.034657): C(5.05 m, 100 d) 0.3229 vs 0.4545
(−29 %). Typing the half-life itself (20) removes everything. Detect: `--halflife T [TS]` (converted with
ln 2) or `--lam`.

### P7 FIRST_ORDER_DECAY and ZERO_ORDER_DECAY together: MF6 applies zero-order

Both keywords are accepted; the .lst says "FIRST-ORDER DECAY IS ACTIVE. ZERO-ORDER DECAY IS ACTIVE." and no
warning. Batch (rate 0.1): C fell linearly 0.9, 0.8, ... to 0 at 10 d (zero-order). Column (variant
`both_keywords` on decay_aq): C(5.05 m, 100 d) 0.5538 vs 0.6425, t50 31.40 vs 26.13 d. On decay_both the
decay_sorbed 0.0347 read as g/kg/d (= 68.9 g/m³/d) made the GWT solve fail: "Simulation convergence
failure". check_reactive FAILs "one decay order only" by default.

### P8 Decay arrays without a decay keyword are ignored

Tested (variant `no_keyword`: decay and decay_sorbed given, first_order_decay off): C(5.05 m) 1.0000 vs
0.4545, no message. check_reactive FAILs "decay rates are used" by default.

### P9 Zero-order units differ by phase; MF6 stops decay at C = 0

Zero-order `decay` is g/m³/d of WATER (loss θγV), `decay_sorbed` g/kg/d of SOLID (loss ρbγsV); a negative
value is production. Batch mode `zero` (C0 = 1): γ = 0.05, no sorption: C(10 d) 0.5000, 0 from 20 d;
γ = 0.05, sorbed inert: 1 − 0.02786 t, C(10 d) 0.7214; γ = 0.05, γs = 2.5e-5 g/kg/d: 1 − 0.1386 t, 0 from
7.2 d; γ = −0.02 (production): 1.1114 at 10 d, 1.446 at 40 d (unbounded). The cell stops at C = 0
(−8e-19): MF6 6.8.1 limits zero-order decay to the mass present, so mass is conserved (batch without
sorption: 0.2500 g decayed of 0.2500 g; the rate % discrepancy −200 % on the dead step is round-off at
3.5e-17 g/d). With a sorbed phase the approach to 0 is slower than the analytical kink (sorbed inert:
7.3e-6 at 40 d vs 0 from 35.9 d). Tested (variant `gs_volumetric`, γs typed as 0.05 in g/m³/d units =
2000× too fast): C(2 d) 0.0679 vs 0.7228, `--batch` NRMSE 13.1 % (FAIL). Detect: `--zero G GS`, `--batch`.

### P10 MF6 does not decay negative concentrations; undershoots let decay remove more than exists

Batch with strt = −1 and first-order λ = 0.1: C stays −1.000 for 20 d, DECAY = 0 (zero-order: the same);
the sorbate file holds S = Kd·C = −1e-4 (linear). So decay of a negative C does not CREATE mass, but an
oscillating solution is not damped either: positive overshoots decay, negative undershoots stay. Tested
(variant `central`: ADV CENTRAL, α_L = 0.002 m, grid Pe 50, a 1-m initial plume flushed by clean water):
Cmin −142, Cmax 114, decayed 5.2046 g of 0.44875 g present, while the MF6 budget discrepancy stays
0.00 %. Milder (Pe 10, α_L 0.01): Cmin −0.216, decayed 0.3434 g vs 0.3378 g with TVD (+1.7 %). A step
input with CENTRAL overshot (Cmax 1.07) but did not undershoot. TVD: Cmin −4e-12. check_reactive FAILs
"decayed mass <= mass available" by default, and "C >= −0.001 max|C|" with ADV CENTRAL. With TVD or
UPSTREAM an undershoot is INFO up to 1 % of max|C| and WARN above: MF6's TVD is not strictly positive and
XT3D dispersion adds small negatives (bench HTR05 / MTR05, TVD, correct answers: −0.13 % and −0.19 %).

### P11 A chain coupled through SRC must use the parent's decay of the SAME step

MF6 has no reaction network: one GWT model per species; the daughter gets SRC = yield × (parent
DECAY-AQUEOUS + DECAY-SORBED) per cell. Two ways tested, both exact for MF6's implicit step:
(1) **two passes** (mode `chain`): run the parent alone, read its decay per step and cell from the budget
file, run parent + daughter with one stress period of one step per time step; (2) **API** (mode
`chain_api`): libmf6 through ctypes, solutions solved in creation order GWF, parent, daughter; after the
parent's solve set `DAUGHTER/SRC-1/SMASSRATE` from the parent's new C, then solve the daughter. Both
match the discrete backward-Euler Bateman solution to 8e-8 and each other exactly. Setting the rate one
step late (variant `lag`; also what the API gives if the rate is set before the parent's solve, tested:
peak 0.76009) is first-order explicit coupling:

| Δt (d), kA·Δt | same step: C_B peak, error | NRMSE vs Bateman | lagged: peak, error | NRMSE |
|---|---|---|---|---|
| 2, 0.139 | 0.71470, −3.62 % | 2.89 % | 0.81378, +9.74 % | 9.12 % |
| 1, 0.069 | 0.72786, −1.85 % | 1.48 % | 0.77831, +4.95 % | 4.59 % |
| 0.5, 0.035 | 0.73463, −0.94 % | 0.75 % | 0.76009, +2.50 % | 2.30 % |
| 0.25, 0.017 | 0.73807, −0.47 % | 0.38 % | 0.75086, +1.25 % | 1.15 % |
| 0.1, 0.007 | 0.74016, −0.19 % | 0.15 % | 0.74529, +0.50 % | 0.46 % |

(A: t½ 10 d, Kd 1e-4; B: t½ 30 d, Kd 5e-5; both phases decay; yield 1; continuous peak 0.74157 at
23.8 d; kA = effective total-mass rate.) Both are first order in Δt; the lag has the opposite sign and
2.6× the error. With an exponentially decaying parent (batch) a lag looks exactly like a yield of
1 + kAΔt (ratio 1.0347 here), so check_reactive WARNs by default and decides with `--yield Y`.

### P12 The daughter is born from BOTH phases of the parent

Feeding only DECAY-AQUEOUS (variant `no_sorbed_source`): C_B peak 0.40926 vs 0.73463 (−44 % =
ρbKd/(θ + ρbKd) = 0.443 of the parent mass is sorbed and decays there). The yield is the mass of B per
mass of A decayed (molar mass B / A for a 1:1 reaction). Detect: `--yield Y` (FAIL "follows
DECAY-AQUEOUS only"), `--chain PARENT`.

### P13 Rates set through the API are not in the input files

After an API run the SRC file still holds the initial rate (variant `no_writeback`): the workspace does
not re-run to the same answer and both check_reactive ("SRC mass applied = input rate x time": 0.4412 vs
0) and check_ist ("mass in = rate x time") FAIL. The template writes the applied rates back as stress
period data. modflowapi 1.0.1 and xmipy are now installed (see api-builder for the standard route); the template's `_Lib` wraps `libmf6.so`
(`.bin/_mf6_6_8_1/libmf6.so`) with ctypes (initialize, prepare_time_step, prepare_solve, solve,
finalize_solve, finalize_time_step, get_value_ptr_double).

### P14 strt is the aqueous C; the sorbed phase starts in equilibrium with it

There is no separate initial sorbed concentration in MST: S(t = 0) = isotherm(strt). Tested (mode zero):
initial mass 1.59625 g = aqueous 1.0 + sorbed 0.596 g; per sorbing cell (θ + ρbKd)C0V = 0.449 g, not
θC0V = 0.25 g (+79.5 %). A soil with a known sorbed load S0 needs strt = S0/Kd (linear); clean solids
under contaminated water cannot be represented in MST (use IST kinetic sorption, ist-builder).

### P15 Nonlinear isotherms need Courant ≤ 1

Freundlich column, MODERATE IMS, the same grid:

| Δt (d) | Courant v·Δt/Δx | front width (m) | t50(5.05 m) (d) | x50(36 d) (m) |
|---|---|---|---|---|
| 0.025 (Δx 0.025, fine reference) | 0.4 | 1.167 | 22.565 | 8.039 |
| 0.1 (template) | 0.4 | 1.261 | 22.633 | 8.037 |
| 0.5 | 2 | 1.666 | 22.743 | 8.020 |
| 1 | 4 | 2.146 | 22.884 | 7.997 |
| 2 (variant `big_dt`) | 8 | 3.008 | 23.228 | 7.941 |

Traveling wave 1.169 m. The large step smears the self-sharpening front (2.6× wider at Courant 8,
NRMSE 9.4 % vs the wave) with Normal termination. check_reactive WARNs a Courant number from 1 to 4 and
FAILs above 4 for Freundlich/Langmuir (and `--front` the width, 15 % tolerance): up to Courant 4 the
arrival time moves by less than 1.5 %, and a step the problem prescribes is not a setup error (bench
MTR01: 10-d steps, Courant 1.81).

## Loud pitfalls (MF6 or flopy stops)

### P16 decay_sorbed is required when sorption and decay are both on

"DECAY_SORBED not provided in GRIDDATA block but decay and sorption are active." Give it explicitly:
equal to decay for both phases, 0 for aqueous-only (P5). Without sorption MST does not need it.

### P17 The sorption keyword takes a string

`sorption="langmuire"`: "Unknown sorption type was specified. Sorption must be specified as LINEAR,
FREUNDLICH, or LANGMUIR." `sorption=True`: flopy raises AttributeError ("'bool' object has no attribute
'lower'") before writing. Case does not matter ("FREUNDLICH" is accepted).

### P18 Each option needs its arrays

"Freundlich or langmuir sorption is active but SP2 not specified."; "Sorption is active but BULK_DENSITY
not specified."; a decay keyword without `decay`: "First or zero order decay is active but the first rate
coefficient is not specified. DECAY must be specified in GRIDDATA block."

### P19 Freundlich and Langmuir fail with the SIMPLE IMS

The isotherm makes the GWT equation nonlinear (dS/dC infinite at C = 0 for n < 1). Tested, Freundlich
column, Δt = 0.1: COMPLEXITY SIMPLE stopped at step 1 with "Simulation convergence failure" with 25,
200 or 1000 outer iterations and with UNDER_RELAXATION DBD (SIMPLE sets θ = 1, κ = 0: no relaxation);
SIMPLE with DBD θ 0.9, κ 1e-4, γ 0 converged. MODERATE (default 50 outer, DBD) and COMPLEX converged
(identical results); MODERATE with UNDER_RELAXATION NONE failed; outer_maximum 2 or 5 failed (variant
`few_outer`). Langmuir batch: SIMPLE (also with that DBD) failed, MODERATE converged. Use
`complexity="MODERATE"` for nonlinear sorption (template `_gwt(nonlinear=True)`).

## Notes

### Analytical check commands

```bash
python skills_v2/reactive-builder/scripts/check_reactive.py WS                       # default checks
... --rhob 1987.5 --kd 1e-4 --column 5 1                                             # linear: NRMSE 0.60 %
... --halflife 20 20 --column 5 1 --steady 1                                         # decay_both: 0.21 %, 0.39 %
... --lam 0.0346574 0 --column 5 1 --steady 1                                        # decay_aq: 0.30 %, 0.23 %
... --sp2 0.5 --front 1                                                              # freundlich: 0.64 %
... --batch                                                                          # zero: 0.18 %
... --kd 0.5 --sp2 0.01 --batch                                                      # langmuir: 0.000 %
... --gwt daughter --chain parent --yield 1                                          # chain: 0.75 %
```

`--column` inverts the Laplace solution of θR ∂C/∂t = θD C'' − q C' − kC (flux inlet, Talbot); it
equals the closed-form van Genuchten-Alves flux solution of gwt-builder to 2.6e-12 (R = 1 and 1.795).
`--front`: traveling wave α_L dc/dz = β(c − c^n), c = C/C0, z = x − ut, u = qC0/(θC0 + ρbKf C0^n),
β = uρbKf C0^(n−1)/q; closed form z = z0 + α_L/(β(1 − n)) ln(1 − c^(1−n)) (a finite toe for n < 1),
placed by mass. `--batch` integrates d/dt[θC + ρbS(C)] = SRC − loss per cell (scipy, continuous time),
so the comparison contains the time-step error. `--chain`: Bateman with the effective total-mass rates
k = (λθ + λsρbKd)/(θ + ρbKd).

### Choosing the chain coupling

Two passes need nothing beyond flopy and work for any one-way chain (A → B → C: one pass per species);
the API needs `libmf6.so` and gives the same answer in one run, and is the only way when the parent
depends on the daughter (reversible reactions; not tested here). Either way: one time step per stress
period for the SRC (SRC is constant over a period; with nstp > 1 check_reactive WARNs "not proportional").
Per-cell coupling in a column: `parent_decay_rates` returns (nsteps, ncells) from the parent's budget file
(MST `save_flows` and OC BUDGET ALL); the API version uses the parent's X array.

### check_all

check_all runs check_reactive (`--gwt NAME --gwf GWF`) on every GWT model whose MST sets sorption or decay
(options or griddata arrays; registry key `reactive`). A chain daughter is also checked by check_ist (SRC),
whose "mass in = rate x time" catches P13.

### P20 Each species of a chain needs its own source column and the same flow field

Step 2b: HTR01 (Sonnet v2.5): sequential passes reused one WEL with aux CONCENTRATION = 150 (the PCE leak) for every species: cis-DCE 560 vs 132 ug/L. MTR05 (Sonnet v2.5): NH4 and NO3 SSM read the same lagoon aux 40 mg/L: NO3 76.3 vs 60.4 mg/L. MTR05 (Haiku v2.6.2): the nitrate pass left the lagoon WEL out of its GWF: NO3 72.8 vs 60.4 mg/L. Build one GWF with one aux column per species (tools_reactive.chain_sources) and point each species' SSM at its own column. The finish check (chain_check) flags transport models that read the same non-zero aux of one package, and transport passes whose flow models differ.

