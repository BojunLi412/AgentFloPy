---
name: buy-builder
description: Build, run and check MODFLOW 6 variable-density flow (GWF + BUY, optionally VSC) coupled to GWT (salinity) or GWE (temperature) in FloPy — seawater intrusion, saltwater wedges, Henry problem, freshwater lenses under islands, brine sinking and free convection, temperature-dependent density, viscosity effects on flow. Use gwt-builder / gwe-builder when density and viscosity can be ignored (criterion in §1).
---

# BUY builder

Start from `reference/buy_template.py` (MF6 6.8.1, flopy 3.11; GWF + BUY (+ VSC) coupled to GWT or GWE;
modes `henry`, `wedge`, `convect`, `vsc`; each passes `scripts/check_buy.py` against a published or
analytical result). gwf-, gwt- and gwe-builder pitfalls all still apply. Evidence, the benchmark table
and the density-criterion test: `details.md`.
**Units:** m, days, C in kg/m³ TDS (seawater 35). EOS ρ = DENSEREF + DRHODC·(C − CRHOREF): seawater
1000 + 0.7·35 = 1024.5. Viscosity kg/m/s, μ(20 °C) = 1.002e-3.

## 1. Choose

| The user says | Implement as | Pitfalls / test |
|---|---|---|
| "seawater intrusion", "Henry problem" | vertical section, fresh inflow inland, sea = `GHB` on the sea face, bhead = sea level at every depth, aux `CONCENTRATION` 35 in SSM (`henry`) | P3–P7; toe vs 1.38 m |
| "saltwater wedge", "how far inland", "interface depth" | confined, top at sea level, sea-floor GHB offshore + seaward face, fresh flux Q (`wedge`) | P9, P10; Glover/Pool–Carrera |
| "freshwater lens on an island" | half island, `RCH` aux C = 0 + SSM, sea GHB as in `wedge`, start from C = 35 | +5 % vs Ghyben-Herzberg; > 30 yr to form |
| "brine sinking", "free convection", "Elder/Rayleigh" | dense source by `CNC` or inflow + SSM; Ra = K(Δρ/ρ0)H/(n·D) (`convect`) | Ra < 4π² = 39.5: none; P9 |
| "geothermal", "thermal convection", hot/cold density | GWE; BUY `(0, DRHODT, T_ref, "<gwe>", "TEMPERATURE")`, **DRHODT < 0** (≈ −0.29 kg/m³/°C) | wrong sign: stable, silent |
| "viscosity", "warm water flows faster", "ATES" | `ModflowGwfvsc` on GWE, NONLINEAR, `cviscref` = T at which K was measured (`vsc`) | P12; Q 2.4× from 10 to 50 °C |
| "salinity changes viscosity" | VSC LINEAR on GWT, `viscref` ~ 8.9e-4…1e-3, `dviscdc` 1.923e-6 | P12; Henry toe +1.0 % |
| small contrast, "brackish", "tracer" | **plain GWT** if M = (Δρ/ρ0)/∇h ≲ 1 and Ra < 4π², else BUY (seawater at i = 0.001: M = 25) | details: criterion |
| C unit, C_sea, dispersivities or sea boundary not stated | **ask** or state the assumption (TDS kg/m³, 35) | P1 |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0; Henry toe correct = 1.401 m, published 1.37–1.39)

- **P1 Silent. The EOS slope must match the concentration unit.** DRHODC 0.7 kg/m³ TDS, 7e-4 mg/L, 24.5 normalized C; normalized C with 0.714 → no intrusion at all (details.md P1).
- **P2 Silent. Density needs BUY *and* a GWF-GWT (GWF-GWE) exchange in one simulation.** No BUY: Henry C_max 8.5e-6, no wedge, 0 % budgets (details.md P2).
- **P3 Silent. The sea boundary must be in SSM.** GHB left out: seawater enters at C = 0, C_max 4.5e-5, no toe; check FAILs it (details.md P3).
- **P4 Silent. GHB/RIV/DRN need the boundary density** (aux `DENSITY` or the BUY species aux). Aux named `SALT`: GHB inflow 0.0 vs 1.744 m³/d, no intrusion (details.md P4).
- **P5 Silent. A CHD sea boundary sits at the cell centre and its C is simulated.** CHD toe 1.324 m (−5.5 %) vs GHB on the face 1.401 (details.md P5).
- **P6 Silent. MF6 BUY uses hydraulic heads: the sea boundary is sea level at every depth.** SEAWAT freshwater heads: toe 0.967 m vs 1.401 (22 % of the box); check FAILs depth-varying heads (details.md P6).
- **P7 Silent. MF6 GWT multiplies DIFFC by porosity** (DIFFC = the pore-water coefficient, tau x D0: gwt section 1). Henry b = 0.1 needs diffc 1.629 m²/d; 0.57024 gives the Pinder variant, toe 1.184 m (details.md P7).
- **P8 Silent. IMS closure: rclose must be small against cell flows.** SIMPLE defaults: toe 0.963 m, C_max 46.7 > 35, flow budget 200 %, Normal termination (details.md P8).
- **P9 Silent. Know which result is grid- and dispersion-sensitive.** Henry converged at 80×40; convection Sh 3.021 → 2.736 with refinement; wedge toe 23 % short of sharp Glover from mixing (details.md P9).
- **P10 Silent. Steady state takes long.** Wedge toe 63 m at 920 d, 74.18 m at 3650 d; lens still deepening after 12 000 d (details.md P10).
- **P11 Silent. Density lags one step; keep the buoyancy Courant number Cr_b ≲ 20.** Stable box: Sh 1.000 at Cr_b 38, 4.74 at 57, 16.9 at 190 (spurious convection) (details.md P11).
- **P12 Silent. VSC: K is the conductivity at `cviscref`; LINEAR is in viscref units.** 10 vs 50 °C water: Q −23 % / +84 %; viscref left at 1.0 → no effect; dviscdc 1.923e-3 → no intrusion (details.md P12).
- **P13 Silent. Never set the solution-group MXITER > 1 on MF6 6.8.1.** Toe 1.4506 vs 1.5451, salt mass created (3.03 vs 1.51) with 0.00 % printed; check FAILs it (details.md P13).
- **P19 Silent. Follow a stated sea-boundary convention; near the toe report both.** "Specified-head cells in the last column" means CHD there, started from C_sea; at a gallery on the toe face GHB vs last-column CHD gave 224.6 vs 281.5 mg/L (HSP01) (details.md P19).
- **P14 Loud. Absurd density.** mg/L with DRHODC 0.7 (ρ 25 500) → convergence failure at step 8 (details.md P14).
- **P15 Loud. BUY species not coupled.** Name typo or FMI flow-only run → "Buoyancy Package does not have a concentration set" (details.md P15).
- **P16 Loud. CG on the transport IMS.** "ASYMMETRIC COEFFICIENT MATRIX"; use BICGSTAB for both (details.md P16).
- **P17 Loud. GWE CND with `alh` but no `ath1`.** Error blamed on flow.npf; fix in CND (details.md P17).
- **P18 Loud. IMS order.** Create the GWF IMS before the GWT/GWE one (gwt-builder P10; details.md P18).

## 3. Workflow

1. **Restate:** section geometry, K, n, α_L/α_T, diffc (MF6 × porosity, P7), C unit and C_sea, EOS
   (DENSEREF, DRHODC, CRHOREF; ρ_sea), sea boundary (GHB on the face, sea level at every depth, aux C,
   SSM), fresh inflow Q or inland head, recharge, VSC if T varies, duration. Compute M and Ra (§1).
2. **Size:** toe δKB²/(2Q) (upper bound, P9); steady after ≈ 3·n·B·x_toe/Q (P10); Δz ≤ B/40 near the
   interface; Δt from Cr_b ≲ 20 (P11); grid Pe = Δx/α_L ≲ 2 or state it.
3. **Copy the template** (`henry`, `wedge` also for lenses, `convect`, `vsc`); keep the PITFALL
   comments, one DIS dict for GWF and GWT, MXITER = 1 and the template IMS;
   `run_simulation(silent=True, report=True)`, print the buffer tail on failure.
4. **Check:** `python skills_v2/tools/check_all.py WS` (budgets, wiring P2–P4/P6/P13, EOS, lag) plus
   `--pass "buy:--cmin 0 --cmax 35"` and the benchmark that fits: `--henry 1.38`,
   `--wedge Q K B X_COAST`, `--sherwood 2.651` (Ra = 100), `--vsc`. Template results are in details.md.
   Selftest: `python skills_v2/buy-builder/scripts/selftest.py --exe ./.bin/mf6` (~80 s).
5. **Read results** with `skills_v2/tools/mf6_read.py`: `value_at` / `series_at(..., text="CONCENTRATION")`
   (or `"TEMPERATURE"`) for C/T at (x, y); `time_to_threshold` for arrival at 0.5·C_sea;
   `budget_term` for sea-boundary inflow (e.g. `"GHB"`) and salt mass. Heads are hydraulic heads
   (freshwater head = h + (ρ/ρ0 − 1)(h − z)). The toe is printed by `--henry` / `--wedge`.
6. **Report:** toe and interface (0.5 isochlor) with units and origin of x, mixing-zone width
   (0.1–0.9), Ghyben-Herzberg/Glover as a bound, steady state reached (P10), grid/Cr_b/dispersivity limits.

## 4. Hand-offs

- Passive solute or heat with M ≲ 1 and Ra < 4π² → gwt-builder / gwe-builder. Pathlines → prt-builder
  (PRT uses the BUY flow field from the coupled run's `.hds`/`.cbc`).
- Unsaturated zone, tides, lakes/streams with density (LKT/SFT with `flow_package_auxiliary_name`), 3D
  upconing: possible in MF6 but outside the verified template; state it.
- SEAWAT models: convert freshwater-equivalent heads to hydraulic heads (P6).
