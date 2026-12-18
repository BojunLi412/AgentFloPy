---
name: gwe-builder
description: Build, run and check MODFLOW 6 heat transport (GWF + GWE) models in FloPy — thermal plumes, warm/cold water injection, aquifer thermal energy storage, heated boundaries, conduction from a hot/cold zone, direct heat sources (ESL). Not for solutes (use gwt-builder), pathlines (use prt-builder), or density/viscosity feedback of temperature on flow (use buy-builder).
---

# GWE builder

Start from `reference/gwe_template.py` (MF6 6.8.1, flopy 3.11): a verified GWF + GWE
model with six modes, each passing `scripts/check_gwe.py` with an analytical comparison.
Build the flow part with gwf-builder. **Units:** GWE rates use MODEL time units: with DAYS,
KTW/KTS in J/d/m/°C (W/m/°C × 86400), ESL `senerrate` in J/d (W × 86400); ρ in kg/m³,
c in J/kg/°C, T in °C (P1). Evidence for every pitfall: `details.md`.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "water entering from the left is 25 °C" | inflow `CHD`/`GHB` with `auxiliary=["TEMPERATURE"]` + SSM `("CHD-1","AUX","TEMPERATURE")` | heat enters only with inflow; outflow leaves at cell T |
| "boundary held at 25 °C", "heated wall" | `CTP` on those cells | forces T; still needs SSM for every GWF boundary (P14) |
| "a warm zone exists at t = 0", "after a heat pulse" | `ModflowGweic(strt=array)` with ambient elsewhere | set ambient explicitly (P3) |
| "inject 2 m³/d of 25 °C water", "ATES well", "cold-water reinjection" | `WEL` Q > 0 + aux TEMPERATURE + SSM entry | a pumping well (Q < 0) removes heat at cell T (mf6io SSM rule) |
| "a heater of 100 W", "heat source, no water" | `ESL` with `senerrate` = W × 86400 (J/d) | adds energy without water (P1) |
| recharge / river at some temperature | aux TEMPERATURE on that package + SSM entry | `AUXMIXED` for RCH/EVT that can withdraw water |
| the source mode or temperature of ambient inflow is not stated | **ask** | CTP and CHD+SSM give different heat fluxes |

## 2. Pitfalls

Tested on MF6 6.6.2 and re-verified on MF6 6.8.1 / flopy 3.11.0 unless marked mf6io rule.

- **P1 Silent. KTW, KTS and ESL `senerrate` are per model time unit (× 86400 for W with DAYS).** W values gave T(5 m) = 10.000 vs 16.884 °C (NRMSE 13.9 %); ESL 100 stored 1.0e4 J, not 8.64e8 J (details.md P1).
- **P2 Silent. Every inflow package needs aux TEMPERATURE and an SSM entry, ambient too.** Unlisted sources enter at 0 °C: a 25 °C WEL left out made a 7.10 °C plume (correct 14.35 °C) (details.md P2).
- **P3 Silent. Set GWE IC `strt` explicitly.** flopy writes `CONSTANT 0.0`: T ≈ 0 °C ahead of the front instead of 10 °C (details.md P3).
- **P4 Silent. `heat_capacity_solid` is J/kg/°C and `density_solid` is GRAIN density.** c_s in kJ gave t50 = 15.0 vs 39.8 d (2.7× early); bulk density 33.6 d (16 % early) (details.md P4).
- **P5 Silent. Heat moves at v/R, not v.** t50 = 39.8 d vs x·R/v 39.7 d vs x/v 14.9 d; Ogata-Banks without R 44.7 % vs 1.7 % NRMSE (details.md P5).
- **P6 Silent. Omitting KTS makes the solid non-conducting.** T(2.5 m) = 10.19 instead of 17.18 °C; give both KTW and KTS (details.md P6).
- **P7 Silent. Omitting ADV with flow is not an error.** T_max = 375 °C from a 25 °C source (details.md P7).
- **P8 Silent. GWE DIS must equal GWF DIS; MF6 does not check.** delr 1.0 vs 0.5 ran normally: T(39.75 m, 40 d) = 10.00 instead of 17.66 °C (details.md P8).
- **P9 Silent. `ModflowGweadv` defaults to UPSTREAM; use TVD, Pe ≤ ~2, Courant ≤ 1.** Block peak 18.02 vs 19.81 °C analytical (TVD 19.09); `--ogata` 3.0 vs 1.7 % cannot catch it (details.md P9).
- **P10 Silent. Use `printrecord=[("BUDGET","ALL")]` in both OC packages.** Otherwise 1 budget per .lst instead of 400 steps checked (details.md P10).
- **P11 Silent. The template's `xt3d_off=True` is only for 1D grid-aligned flow.** In 2D, XT3D off vs on differed by 0.58 °C (~6 % of the rise) beside a well; drop it in 2D/3D (details.md P11).
- **P12 Silent. flopy DIS defaults `nrow=ncol=2`; pass nlay, nrow and ncol.** CHD inflow 13.15 vs 6.69 m³/d, T(50 m) 12.22 vs 14.35 °C (details.md P12).
- **P18 Silent. "Vertical transverse dispersivity" is CND `ath2`, not `atv`.** `ath2` defaults to `ath1`, `atv` acts only on vertical flow: T rise 5 m above a source 3.61 (atv only) vs 0.89 °C (ath2 = 0.1); set `ath2 = atv`; audit WARNs (details.md P18).
- **P13 Loud. Create the GWF IMS object before the GWE IMS.** "the IMS specified for GWF must be listed in mfsim.nam before the IMS for GWE" (details.md P13).
- **P14 Loud. SSM is mandatory when GWF has any boundary package, even CTP-only.** "Flow model has boundary packages, but there is no SSM package" (details.md P14).
- **P15 Loud. The WEL aux name must equal the SSM auxname.** `TEMP` vs `TEMPERATURE` → "Auxiliary name cannot be found" (details.md P15).
- **P16 Loud. EST needs `heat_capacity_solid` and `density_solid`.** No defaults: "HEAT_CAPACITY_SOLID not specified in griddata block" (details.md P16).
- **P17 Loud. FMI needs `save_saturation=True` (plus `save_flows`) in GWF NPF.** "Saturation not found in budget file"; with it FMI matched coupling exactly (max |ΔT| = 0.0) (details.md P17).

Always `run_simulation(silent=True, report=True)` and print the buffer tail on failure.

## 3. Workflow

1. **Restate** in one block: grid, flow drivers, n, α_L/α_T, ρ/c of water and grains,
   KTW/KTS **in J/d/m/°C**, ambient T, the source mode from §1, duration, output. State
   every assumed property (typical values in details.md Notes).
2. **Size it:** v = K·i/n, front speed v/R (P5); conduction length 2√(κt); run
   ≈ 1.5 × x·R/v for a breakthrough; Pe and Courant per P9.
3. **Copy the template** with the mode that fits: `chd_aux` (inflow at T), `ctp` (fixed T),
   `ic_zone` (initial warm zone), `well` (injection), `esl` (heater), `conduction` (no
   flow). Keep the P-numbered `PITFALL` comments.
4. **Check:** `python skills_v2/tools/check_all.py WS` (includes the unit check, the only
   one that catches P1/P4/P6), then with `--pass "gwe:ARGS"`: `--tmin T_AMB --tmax T_SRC`
   (always); `--ogata X T0 T1 --inlet flux` (CHD/WEL+SSM) or `--inlet dirichlet --x0 Δx/2`
   (CTP); `--erfc X T0 T1 --x0 X0` (no-flow CTP step); `--block X1 X2 T0 T1` (initial
   zone); `--mix X` (well, (X − x_well)·R/v ≤ t_end/2); `--esl RATE_J_PER_D T0` (closed
   box). Analytical checks confirm self-consistency, not your unit conversion. Commands
   and template results: details.md Notes. A FAIL is a finding; never drop it.
5. **Read results** with `skills_v2/tools/mf6_read.py`: `value_at` / `series_at` with
   `text="TEMPERATURE"`, `time_to_threshold` / `time_to_reach` for front arrival,
   `budget_term(lst, term, t0, t1, package=...)` for energy in/out,
   `pumped_concentration(ws, "WEL-1")` for T of extracted water.
6. **Report:** front arrival vs x·R/v, whether spreading is α_L·v or conduction
   dominated, energy balance, numerical limits (Pe, Courant, front at the outflow edge).

## 4. Hand-offs

- Flow part → gwf-builder. Solutes → gwt-builder. Travel paths, capture zones → prt-builder.
- Temperature-dependent density or viscosity → buy-builder (BUY/VSC). Freezing and vadose
  heat → out of scope; say so. DISV grids → disv-builder.
- Flow from an earlier run: `ModflowGwefmi` with the `.hds`/`.cbc` (P17).
