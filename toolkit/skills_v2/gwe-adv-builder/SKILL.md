---
name: gwe-adv-builder
description: Build, run and check heat transport in MODFLOW 6 advanced flow packages with FloPy — stream temperature (SFE on SFR) fed by warm groundwater or a warm inflow, lake temperature (LKE on LAK) as a mixed tank with inflows, lakebed conduction and evaporation, the temperature of water pumped from a multi-layer well (MWE on MAW), heat carried by infiltration through the vadose zone (UZE on UZF), and energy moved by MVR (MVE). Load with gwe-builder (aquifer heat) and the flow skill of the package (sfr/lak/maw/uzf-builder).
---

# GWE advanced-package builder

Template `reference/gwe_adv_template.py` (MF6 6.8.1, flopy 3.11.0): GWF + GWE with modes sfe, mve,
lke, mwe, uze; each passes `scripts/check_gwe_adv.py` with an exact mixing / tank / well balance or
the UZE front speed; `scripts/selftest.py` runs them all plus 4 negative controls (28 s). Build the
flow package with its skill and the aquifer heat with gwe-builder: their pitfalls still apply.
**Units:** m, d, J, °C. ktf, KTW, KTS in J/d/m/°C (W/m/°C × 86400); energy rates J/d. Evidence: `details.md`.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "stream temperature", "warm groundwater discharge", "a warm tributary / effluent" | SFR + `ModflowGwesfe` (`INFLOW` T per reach, ktf/rbthcnd) | mode sfe; P1, P2, P7 |
| "pumped groundwater discharged to the stream", canal via MVR | + `ModflowGwfmvr` + `ModflowGwemve` | mode mve; P12 |
| "lake temperature", "warm inflow into a lake", "mixed tank" | LAK `inflow`/`withdrawal` + `ModflowGwelke` (`EXT-INFLOW` T, strt) | mode lke; P3, P6 |
| "lake exchanges heat with the air / sun" | not in MF6 6.8.1: `status CONSTANT` + observed T, or say so | P14 |
| "temperature of the pumped water", multi-layer well, ATES well bore | MAW + `ModflowGwemwe` (`RATE` T for injection) | mode mwe; plain WEL: gwe-builder |
| "heat front through the unsaturated zone", "warm infiltration" | UZF + `ModflowGweuze` (`INFILTRATION` T) | mode uze; P8, P9 |
| a fixed-temperature river, heat only in the aquifer | RIV/CHD + aux TEMPERATURE + SSM (gwe-builder) | no feature package needed |
| bed conductivity, bed thickness, inflow or rain temperatures not stated | **ask** (or state typical ktf 1–2 W/m/°C) | P2, P7 |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0; evidence in details.md)

- **P1 Silent. ktf is J/d/m/°C with DAYS (W/m/°C × 86400), like KTW/KTS.** W values switch conduction off: stream rise −16 % (8.757 vs 8.897 °C), lake 22.95 vs 20.69 °C at 180 d (details.md P1).
- **P2 Silent. Every feature inflow needs its temperature (INFLOW, EXT-INFLOW, RAINFALL, RUNOFF, injection RATE, INFILTRATION); unset = 0 °C.** Stream 2.09 vs 8.90 °C, lake 1.37 vs 22.95, injection cell 0.35 vs 29.31 (details.md P2).
- **P3 Silent. The feature `strt` is its own IC; GWE `ic` never reaches SFE/LKE/MWE.** Lake strt 0: 7.05 vs 14.23 °C at 30 d; UZE strt is ignored (held at the cell T) (details.md P3).
- **P4 Silent. Without SFE/LKE/MWE/UZE, SFR/LAK/MAW/UZF water enters the aquifer at 0 °C.** Idle MAW conduit 0.03 vs 10.14 °C; UZF recharge 0.98 vs 18.11 °C; pumping-only MAW is safe (details.md P4).
- **P5 Silent. Feature temperatures are not in gwe.ucn (UZE is: it equals its cell).** Stream 8.20 vs cell 13.95 °C; save temperature_filerecord + budget_filerecord, read `feature_temperature` (details.md P5).
- **P6 Silent. Evaporation removes latent heat (default L = 2.4535e6 J/kg) and nothing adds heat back.** 3 mm/d on the lake: −4.45 °C at 180 d vs 22.97 °C without; bounds check FAILs (details.md P6).
- **P7 Silent. Conduction = ktf · FLOW-AREA / rbthcnd (fthk); the feature stores heat only in its water.** A = rwid·rlen 1000 m², lake 90 000 m², MAW 2πr·L 6.283 m²; lakebed C 1.17e10 vs ρcQ 2.09e10 J/d/°C (details.md P7).
- **P8 Silent. UZE heat front moves at finf ρw cw / ((θ − θr) ρw cw + (1 − n) ρs cs): residual water holds no heat.** 0.04343 vs 0.04344 m/d predicted, 0.03919 with θ; 4.6× slower than UZT solute (details.md P8).
- **P9 Silent. The UZE budget THERMAL-EQUIL record is not a per-cell residual.** Cell 2 needs −53 095, file says −1 617 004 J/d (per-cell sums off by 1.00); the GWE model budget is 0 % (details.md P9).
- **P15 Silent. SFE starts the first time step from an empty channel: `strt` is ignored in step 1.** Previous volume 0 (tested 0.000 of V, then 1.000): step-1 T pulled toward 0 °C, 9.603 °C below every source (10-20 °C); judge from step 2 (details.md P15).
- **P10 Loud. `flow_package_name` must be the flow pname (or the feature pname equal to it).** "Could not find flow package with name SFR-2" / "... SFE-1" when omitted (details.md P10).
- **P11 Loud. With FMI, list ("SFR-1", "gwf.sfr.cbc") in FMI packagedata.** Else "Could not find flow package with name SFR-1"; with it FMI = coupled run exactly (max |ΔT| 0.0) (details.md P11).
- **P12 Loud. MVR in GWF needs MVE in GWE.** "GWF water mover is active but the GWT MVT package has not been specified"; with MVE reach 1 9.757 vs 8.202 °C (details.md P12).
- **P13 Loud. rbthcnd / fthk must be > 0.** "Specified thickness used for thermal conduction MUST BE > 0"; use ktf = 0 for no conduction (details.md P13).
- **P14 Loud. No atmospheric heat exchange in LKE/SFE.** "Unknown LKE data keyword: SHORTWAVE"; hold an observed T with `status CONSTANT` (tested 18.000 °C) (details.md P14).

Always `run_simulation(silent=True, report=True)` and print the buffer tail on failure.

## 3. Workflow

1. **Restate** in one block: the flow model and package (their skills), the aquifer heat model
   (gwe-builder: n, ρs cs, KTW/KTS), then per feature: strt (P3), ktf in J/d/m/°C and rbthcnd/fthk
   (P1, P7), the temperature of every inflow, rain, runoff, injection or infiltration (P2),
   evaporation and its latent heat (P6), movers (P12), duration, requested output (P5).
2. **Size:** stream mixing ΔT ≈ Σ q_gw (T_gw − T) / Q; lake τ = V/Q; well T = flow-weighted layer T;
   UZE front v_h (P8) vs conduction length 2√(κt) (details.md Notes).
3. **Copy the template** with the mode that fits (sfe, mve, lke, mwe, uze); keep the flow package
   pnames and the feature `flow_package_name` identical (P10), save the feature temperature and
   budget files, set EST `latent_heat_vaporization` explicitly, keep the `PITFALL` comments.
4. **Check:** `python skills_v2/tools/check_all.py WS` (termination, budgets, feature packages
   present, ktf units, inflow temperatures, feature energy balance, bounds), then with
   `--pass "gwe_adv:ARGS"`: `--mixing` (SFE, steady), `--tank T_IN` (closed constant-volume lake),
   `--pumped` (MWE), `--front T0 T1 --gwt GWT` (UZE column), `--tmin/--tmax`. The analytical
   options confirm self-consistency; only checks 3, 4 and 6 catch P1, P2, P4, P6. A FAIL is a
   finding; never drop it. Direct call:
   `python skills_v2/gwe-adv-builder/scripts/check_gwe_adv.py WS --gwf gwf --gwe gwe [options]`.
5. **Read** with `skills_v2/tools/mf6_read.py` (also re-exported by `scripts/tools_gwe_adv.py`):
   `feature_temperature(ws, feature=1, time=None|t|"all", package="SFE-1"|"SFR-1")` (1-based reach /
   lake / well / UZF cell), `feature_energy(ws, "STRMBD-COND", feature=None)` (J/d, + = into the
   feature); `mf6_read.pumped_concentration(ws, "MAW-1")` (MWE pumped T); `value_at`/`series_at`
   with `text="TEMPERATURE"` for aquifer and UZE cells; `budget_term(gwe.lst, "SFE")` for the
   aquifer side.
6. **Report:** feature temperatures with units and times, the energy terms that set them
   (advection, conduction, evaporation, mover), the checks, and the limits: no atmospheric
   exchange (P14), residual water not counted in UZE (P8), steady vs transient mixing.

## 4. Hand-offs

- Streams, lakes, wells, UZF flow → sfr-, lak-, maw-, uzf-builder (their P-lists apply first).
- Aquifer heat, CTP/ESL, units of KTW/KTS, FMI basics → gwe-builder. Solute counterparts SFT/LKT/
  MWT/UZT → the flow skills; UZT timing vs UZE: mode uze.
- Temperature-dependent density/viscosity → buy-builder. Freezing, ice, radiation-driven lake
  temperature → out of scope in MF6 6.8.1: say so.
