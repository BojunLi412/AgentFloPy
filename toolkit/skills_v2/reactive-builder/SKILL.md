---
name: reactive-builder
description: Build, run and check MODFLOW 6 GWT reactive transport in FloPy — sorption isotherms in MST (linear Kd, retardation, Freundlich, Langmuir), first- and zero-order decay or production in the dissolved and sorbed phases, half-lives, biodegradation, radioactive decay, and multi-species decay chains (parent -> daughter, one GWT model per species coupled through SRC or the MF6 API). Load together with gwt-builder (transport basics) and gwf-builder (flow).
---

# Reactive builder

Template `reference/reactive_template.py` (MF6 6.8.1, flopy 3.11.0), modes linear, decay_both, decay_aq,
freundlich, zero, langmuir, chain, chain_api; each passes `scripts/check_reactive.py` against an analytical
reference (flux-inlet Laplace solution with R and decay, traveling wave, batch ODE, Bateman).
gwt-builder P1-P11 still apply. Evidence: `details.md`.

**Units:** m, d, g, kg of solid: C g/m³ (= mg/L), ρb kg/m³, Kd m³/kg (0.1 L/kg = 1e-4), S g/kg; first-order
rates 1/d; zero-order `decay` g/m³/d of water, `decay_sorbed` g/kg/d of solid.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "Kd", "retardation factor R", "sorbs to the aquifer" | MST `sorption="linear"`, `bulk_density` ρb, `distcoef` Kd | template `linear`; R = 1 + ρbKd/θ (P1, P2) |
| "Freundlich", "S = Kf C^n" | `sorption="freundlich"`, distcoef Kf, sp2 = n | template `freundlich`; MODERATE IMS, Courant ≤ 1 (P15, P19) |
| "Langmuir", "sorption capacity / maximum" | `sorption="langmuir"`, distcoef KL, sp2 = SBAR | template `langmuir` (P3, P4) |
| "radioactive decay", "half-life", "decays everywhere" | `first_order_decay`, decay = decay_sorbed = ln2/t½ | template `decay_both`; steady C = C0 exp(−λRx/v) |
| "biodegradation of the dissolved phase" | `first_order_decay`, decay = λ, decay_sorbed = 0 | template `decay_aq`; steady exp(−λx/v): R drops out (P5) |
| "constant degradation rate", "mg/L per day", "production" | `zero_order_decay` (negative = production) | template `zero`; stops at C = 0 (P9) |
| "decay chain", "parent and daughter", "TCE → DCE → VC", "A → B" | one GWT model per species; daughter SRC = yield × parent decay of the same step | `chain` (two passes) or `chain_api` (libmf6) (P11-P13) |
| "contaminated soil", initial sorbed mass | IC strt = aqueous C in equilibrium (S0/Kd) | MST cannot start out of equilibrium (P14) |
| "rate-limited / kinetic sorption", dual porosity | IST | ist-builder |
| isotherm, rates, half-life basis, which phases decay, or yield not stated | **ask** | factors of 2-1000 (P1-P6, P12) |
| decay chain (PCE -> TCE -> DCE), or several species in sequential passes | ONE GWF, one aux column per species (`aux=["PCE", "TCE", "DCE"]`), each GWT SSM row its own aux name; `tools_reactive.chain_sources()` | a shared aux gives every species the same source C; passes on different flow fields differ (P20); the finish check flags both |
| any 2-D / 3-D transport | DSP with XT3D on (no `xt3d_off`; gwt P14) | the template is 1-D; do not copy xt3d_off into a plan view |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0; evidence in details.md)

- **P1 Silent. ρb·Kd must be dimensionless (kg/m³ × m³/kg).** Kd 0.1 L/kg typed as 0.1: R 795 vs 1.795, C(5 m, 60 d) 0 vs 1; ρb in g/cm³: R 1.0008, t50 12.7 vs 22.7 d; `--kd --rhob` (details.md P1).
- **P2 Silent. bulk_density is the dry bulk density (1 − n)ρs, not the grain density 2650.** R 2.06 vs 1.795, t50 26.05 vs 22.70 d (+15 %); `--rhob` (details.md P2).
- **P3 Silent. Freundlich Kf and Langmuir KL, SBAR carry the C and S units (C g/m³, S g/kg).** C in µg/L with a mg/L Kf: t50 12.96 vs 22.63 d; SBAR 10 mg/kg typed as 10: C 0.0010 vs 1.8456 (details.md P3).
- **P4 Silent. sp2 is the Freundlich EXPONENT but the Langmuir CAPACITY (distcoef = KL).** Swapped: C(10 d) 0.991 vs 1.846, C(40 d) 4.08 vs 82.4 g/m³; `--kd --sp2` (details.md P4).
- **P5 Silent. decay is the aqueous phase only; decay_sorbed = decay for both phases.** Steady C(5 m) 0.4545 both vs 0.6425 aqueous-only: exp(−λRx/v) only if λs = λ; INFO (details.md P5).
- **P6 Silent. MF6 wants λ = ln2/t½, not 1/t½ or t½.** 1/t½: C(5 m) 0.3229 vs 0.4545 (−29 %); `--halflife T [TS]` (details.md P6).
- **P7 Silent. FIRST_ORDER_DECAY + ZERO_ORDER_DECAY: MF6 applies zero-order, no warning.** C(5 m) 0.5538 vs 0.6425; with decay_sorbed it did not converge; default FAIL (details.md P7).
- **P8 Silent. decay arrays without a decay keyword are ignored.** C(5 m) 1.0000 vs 0.4545, no message; default FAIL (details.md P8).
- **P9 Silent. Zero-order decay is g/m³/d of water, decay_sorbed g/kg/d of solid; C stops at 0.** γs in g/m³/d units: C(2 d) 0.068 vs 0.723, `--batch` 13 %; 0.2500 g decayed of 0.2500 g (details.md P9).
- **P10 Silent. MF6 does not decay C < 0, so undershoots let decay remove more than exists.** CENTRAL, Pe 50: Cmin −142, 5.20 g decayed of 0.449 g, budget 0.00 %; default FAIL (TVD undershoot ≤ 1 %: INFO) (details.md P10).
- **P11 Silent. Chain: the daughter's SRC must be the parent's decay of the SAME step.** One step late: C_B peak +2.5 % vs −0.94 % (Δt 0.5 d); both first order in Δt; `--yield` (details.md P11).
- **P12 Silent. The daughter comes from DECAY-AQUEOUS + DECAY-SORBED of the parent.** Aqueous only: C_B peak 0.409 vs 0.735 (−44 %); `--yield Y` (details.md P12).
- **P13 Silent. Rates set through the API are not in the input: write them back.** Not written: SRC input 0 vs 0.4412 g applied, check_reactive + check_ist FAIL (details.md P13).
- **P14 Silent. strt is the aqueous C; the sorbed phase starts in equilibrium S(strt).** Initial mass (θ + ρbKd)C0V = 0.449 g, not θC0V = 0.25 g (+80 %) (details.md P14).
- **P15 Silent. Nonlinear isotherms need Courant ≤ 1.** Freundlich Courant 8: front 3.01 vs 1.17 m wide, t50 +2.6 %, Normal termination; default WARN above 1, FAIL above 4 (details.md P15).
- **P20 Silent. Each species of a chain needs its own source column and the same flow field.** One aux CONCENTRATION shared by every species injects the parent's C for all (cis-DCE x4.3, NO3 +26 %); a pass built on another GWF (lagoon WEL left out) gave NO3 +21 % (details.md P20).
- **P16 Loud. decay_sorbed is required when sorption and decay are on.** "DECAY_SORBED not provided in GRIDDATA block but decay and sorption are active" (details.md P16).
- **P17 Loud. sorption takes "linear", "freundlich" or "langmuir".** "Unknown sorption type was specified"; `sorption=True`: flopy AttributeError (details.md P17).
- **P18 Loud. Each option needs its arrays.** "SP2 not specified", "BULK_DENSITY not specified", "DECAY must be specified in GRIDDATA block" (details.md P18).
- **P19 Loud. Freundlich/Langmuir fail with the SIMPLE IMS; use MODERATE.** SIMPLE: convergence failure at step 1 even with 1000 outer iterations; 2 outer: fails (details.md P19).

## 3. Workflow

1. **Restate** in one block: isotherm and its constants in m, d, g, kg (ρb = (1 − n)ρs, Kd m³/kg, P1-P4),
   which phases decay and the rate λ = ln2/t½ or zero-order γ, γs (P5-P9), initial C (aqueous, P14),
   species and yields for a chain (P11-P12), grid and flow (gwt/gwf-builder).
2. **Size:** front at t ≈ x R/v (linear) or x/u, u = qC0/(θC0 + ρbS(C0)) (nonlinear); steady decay length
   v/(λ + λsρbKd/θ); Courant ≤ 1 (P15), grid Pe ≤ 2 and TVD (P10); chain Δt with k·Δt ≤ 0.035 for ~1 %.
3. **Copy the template** mode that fits; keep `sorbate_filerecord`, OC `printrecord BUDGET ALL`, MST
   `save_flows` (the chain reads the parent's DECAY budget), the MODERATE IMS for nonlinear sorption and
   the PITFALL comments.
4. **Check:** `python skills_v2/tools/check_all.py WS`, then check_reactive options through
   `--pass "reactive:ARGS"` (or `skills_v2/reactive-builder/scripts/check_reactive.py WS ARGS`):
   intended `--sorption --rhob --kd --sp2`, `--lam LAM [LAMS]` / `--halflife T [TS]` / `--zero G [GS]`;
   1D column `--column X C0 [--steady C0]`, Freundlich `--front C0`; closed cells `--batch`;
   chain daughter `--yield Y [--chain PARENT]` (for a batch parent `--yield` decides a lag, P11).
5. **Read** with `skills_v2/tools/mf6_read.py`: `value_at`/`series_at(..., text="CONCENTRATION")`,
   `time_to_threshold`, `mass_inventory(ws, model=...)` (aqueous / sorbed), `budget_term(lst, "DECAY-AQUEOUS",
   t0, t1)` and `"DECAY-SORBED"` (mass decayed, negative = out), `budget_term(lst, "SRC", ...)`; and
   `tools_reactive.py`: `sorbate(ws)` (S, g/kg), `decay_series(ws, model)`, analytical solutions.
6. **Report:** front arrival vs x R/v (or u), steady profile vs the analytical one, mass sorbed / decayed /
   remaining, for a chain the daughter peak and its Δt error (details.md P11 table), check results, NRMSE.

## 4. Hand-offs

- Flow → gwf-builder; SSM, CNC, dispersion, TVD, a non-reactive tracer → gwt-builder.
- Rate-limited (kinetic) sorption, dual domain, SRC mass loadings → ist-builder (IST has its own sorption and
  decay rates; MST and IST must switch them on together).
- Heat → gwe-builder (no decay chains there); density effects → buy-builder; DISV grids → disv-builder
  (check_reactive is tested on DIS only).
- Reactions beyond decay chains (equilibrium speciation, redox, mineral reactions) need a geochemical code
  (PHREEQC coupling through the API); no tested skill exists: say so.
