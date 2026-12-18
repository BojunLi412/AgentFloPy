# BUY builder: details

Evidence for every pitfall in SKILL.md §2, and the longer notes (EOS and units, the benchmark
table of the choices, the density criterion, check commands). The template
`reference/buy_template.py` is GWF + BUY (+ VSC) coupled to GWT or GWE (MF6 6.8.1, flopy 3.11)
with four modes: `henry`, `wedge`, `convect`, `vsc`. Each passes `scripts/check_buy.py` against a
published or analytical result; `scripts/selftest.py` runs them all (~1.5 min). All tested numbers
are on MF6 6.8.1 / flopy 3.11.0.

## Units and equation of state

m and DAYS. Concentration in kg/m³ (= g/L) of TDS: seawater 35. Density in kg/m³.
Equation of state (EOS): ρ = DENSEREF + DRHODC·(C − CRHOREF). Seawater: 1000 + 0.7·35 = 1024.5
(Henry: 25/35 so that ρ = 1025). Viscosity in kg/m/s: μ(20 °C) = 1.002e-3.

## Benchmark and choice table (tested)

| The user says | Implement as | Tested result |
|---|---|---|
| "seawater intrusion into a coastal aquifer", "Henry problem" | vertical cross-section, fresh inflow (WEL or CHD) inland, sea = `GHB` on the sea face with bhead = sea level at **every** depth, aux `CONCENTRATION` = 35, SSM entry; BUY (`henry` mode) | P3–P7. Toe of the 0.5 isochlor on the base vs Henry 1.38 m |
| "saltwater wedge", "how far inland does the salt go", "interface depth" | confined aquifer, top at sea level, sea-floor `GHB` on the top offshore cells + seaward face, fresh flux Q inland (`wedge` mode) | Glover toe δKB²/(2Q) − Q/(2δK) with the Pool–Carrera δ* (P9). Run to steady state: t ≳ 3·n·B·x_toe/Q |
| "freshwater lens on an island" | half island (no-flow centre), `RCH` aux C = 0 + SSM, sea `GHB` offshore as in `wedge`; start from C = 35 | tested (a = 200 m, W = 1 mm/d, K = 10 m/d, B = 30 m): centre isochlor depth 13.4 m vs Dupuit–Ghyben-Herzberg √(Wa²/(δK)) = 12.8 m (+5 %); GH from the simulated head h/δ = 13.05 m. Needs > 30 yr to form (still +0.2 m in the last 2000 of 12000 d) |
| "brine sinking", "dense plume", "free convection", "Elder/Rayleigh" | closed or open section, dense source by `CNC` or inflow + SSM, BUY; Ra = K(Δρ/ρ0)H/(n·D) (`convect` mode) | Ra < 4π² = 39.5: no convection (tested Ra 30 → Sh 1.000; 45 → 1.38; 50 → 1.60). Grid-dependent: P9 |
| "hot/cold water density", "geothermal", "thermal convection" | GWE model; BUY packagedata `(0, DRHODT, T_ref, "<gwe name>", "TEMPERATURE")` with **DRHODT < 0** in kg/m³/°C: pure water 999.70 → 988.03 kg/m³ from 10 → 50 °C is −0.29 on average (−0.2 near 20 °C, −0.45 near 50 °C); the test used −0.375 | tested (hot bottom 50 °C, top 10 °C, Ra = 100): DRHODT −0.375 → Nu 3.09 (convects); +0.375 (wrong sign) → Nu 1.00 (stable, silent) |
| "warm water flows faster", "viscosity", "ATES", "hot injection" | `ModflowGwfvsc` on the GWE species: `thermal_formulation="NONLINEAR"` (Voss 1984: a2 10, a3 248.37, a4 133.15), `cviscref` = the temperature at which K was measured (`vsc` mode) | P12. Q changes 2.4× between 10 °C and 50 °C water |
| "salinity changes viscosity" | VSC LINEAR on the GWT species: `viscref` 8.9e-4…1.0e-3 kg/m/s, `dviscdc` 1.923e-6 (kg/m/s)/(kg/m³) | tested on Henry: toe +1.0 % (1.4150 vs 1.4010 m). Usually negligible for seawater; say so |
| density contrast small, "brackish", "tracer" | **plain GWT** (gwt-builder) if M = (Δρ/ρ0)/i ≲ 1 and Ra < 4π², else BUY | criterion tested below |
| C unit, sea concentration, dispersivities or which boundary is the sea not stated | **ask**, or state the assumption (TDS kg/m³, 35) | the EOS slope depends on the unit (P1) |

## When density can be ignored (tested)

Use the mixed-convection ratio M = (Δρ/ρ0)/|∇h| (buoyancy vs the regional head gradient) for a
plume in regional flow, and the Rayleigh number Ra = K(Δρ/ρ0)H/(n·D) for a dense layer on top of
lighter water. Test: 200 m × 20 m section, K = 10 m/d, n = 0.3, α_L/α_T = 1/0.01 m, a 2-m-thick
CNC source at the top. Plume-centroid drop 89 m downstream, relative to passive GWT:
M = 0.001–0.2 → ≤ 0.03 m; M = 1 → 0.18 m; M = 5 → 6.7 m (i = 0.001) and 7.3 m (i = 0.0002);
M = 25 → 10.0 m and 9.7 m (all vs the passive plume at i = 0.001). The same M gives the same
result at a 5× different gradient, so M is the right number. **Ignore density when M ≲ 1 and
Ra < 4π²; use BUY when M ≳ 1 or when an interface, lens or wedge is the question** (the wedge
exists only because of density, whatever M is). Seawater (Δρ/ρ0 = 0.0245) under a 0.001
gradient has M = 25.

## Pitfalls

Henry numbers are the toe of the 0.5 isochlor on the base, x from the fresh side, correct =
1.401 m, published 1.37–1.39.


## Silent: the run finishes normally and the answer is wrong

### P1 The EOS slope must match the concentration unit

DRHODC = Δρ/ΔC: 0.7 for C in kg/m³ TDS, 7e-4 for mg/L,
24.5 for C normalized to 0–1, ≈ 1.29 for chloride in kg/m³ (19 kg/m³ in seawater). Tested: mg/L with 7e-4 gives
the same toe as kg/m³ (1.4010); **normalized C with 0.714 (Δρ = 0.7 kg/m³) → no intrusion at all, toe none,
Normal termination**. mg/L with 0.7 (ρ = 25 500) is loud (P14). `check_buy.py` prints ρ(C) from the EOS and the
contrast Δρ/ρ0 (seawater 0.0245), WARNs below 1e-3 and FAILs outside 950–1300 kg/m³. For temperature the slope is
negative (§1).

### P2 Density needs BUY *and* a GWF-GWT (GWF-GWE) exchange in one simulation

FMI (flow read from files)
cannot feed density back: BUY in a flow-only run is a loud error (P15), so the tempting "fix" is to drop BUY.
Tested without BUY: Henry C_max = 8.5e-6, no wedge at all, Normal termination, 0 % budgets.

### P3 The sea boundary must be in SSM

Tested: GHB-1 left out of SSM → seawater enters at C = 0,
C_max 4.5e-5 instead of 34, no toe, 0.01 % budget error. `check_buy.py` FAILs any package with a
CONCENTRATION/TEMPERATURE aux that SSM does not list.

### P4 GHB (also RIV, DRN) needs the boundary density

BUY takes it from an aux named `DENSITY`, else from the
aux named in BUY `auxspeciesname` (through the EOS), else it treats the boundary water as **fresh (DENSEREF)**.
Tested: sea GHB with its concentration in an aux called `SALT` (SSM used SALT correctly; BUY looks for
`CONCENTRATION`) → GHB inflow 0.0 vs 1.744 m³/d, no intrusion. aux DENSITY = 1025 with CONCENTRATION: identical
to CONCENTRATION alone (1.4010); **aux DENSITY = 1000 overrides the concentration → no intrusion.** CHD is
different: the CHD cell's own simulated density is used, so its aux name does not matter (CONCENTRATION vs SALT:
both 1.3236). The checker FAILs a GHB/RIV/DRN without DENSITY or the species aux.

### P5 A CHD sea boundary sits at the cell centre, and that cell's concentration is simulated, not fixed

Tested Henry: CHD on the last column (h = 1, aux C = 35, SSM) → toe 1.324 m (−5.5 %); GHB with
cond = K·Δz·Δy/(0.5·Δx) (the MF6-example form, boundary on the face) → 1.401. Use the GHB form, or add a column.

### P6 MF6 BUY uses hydraulic heads: the sea boundary is sea level at every depth

Do not enter SEAWAT-style
freshwater-equivalent heads h_f = h + (ρs/ρf − 1)(h − z). Tested: toe 0.967 m with GHB and 0.943 m with CHD
vs 1.401 (0.43 m = 22 % of the box too far inland). `hhformulation_rhs=True` only moves the density terms to
the right-hand side: the same heads, the same toe (1.4010), the same budgets. The checker FAILs CHD/GHB heads that
vary with depth in one column (ignore only if that gradient is real). Output heads are hydraulic heads too:
a freshwater-equivalent head is h + (ρ/ρ0 − 1)(h − z).

### P7 MF6 GWT multiplies DIFFC by porosity

Henry's b = n·D_m/q = 0.1 needs diffc = 0.57024/0.35 = 1.629 m²/d.
The MF6 example (`ex-gwt-henry-a`) uses 0.57024, i.e. b = 0.035 (the Pinder variant): tested toe 1.184 m
(Pinder references 1.154–1.245) instead of 1.401 (standard 1.37–1.39). The convect test confirms the factor:
Ra = 30 gives a CNC flux of exactly n·diffc·ΔC·A/H (Sh = 1.0000).

### P8 IMS closure: rclose must be small against cell flows

Tested Henry (cell flows ~0.1 m³/d), flow IMS only:
`complexity="SIMPLE"` defaults (BICGSTAB) → toe 0.963 m, C_max 46.7 > 35, flow budget 200 %, Normal termination;
outer_dvclose 1e-2 → toe 1.400 but 198 %; 1e-3 → 23 %; the template (outer 1e-8, inner 1e-9, rclose 1e-6,
BICGSTAB) → 0 %. A loose transport IMS (1e-2) did not change the toe. Only the budget check catches it.

### P9 Grid and dispersion: know which result is grid-sensitive

Tested:
Henry toe (ρs 1024.5) 1.4257 / 1.4172 / 1.4140 / 1.4127 on 20×10 / 40×20 / 80×40 / 160×80: converged at 80×40.
Free convection is not: Ra = 100 Sherwood 3.021 / 2.829 / 2.736 on 20 / 40 / 80 layers (Richardson → 2.65;
published 2.651). Wedge: Δx 2 → 1 m, Δz 0.5 → 0.25 m moved the toe +2 % (74.2 → 75.7 m); the offshore length
20 vs 100 m changed it < 0.1 %. **But the wedge toe is 23 % short of the sharp-interface Glover toe because of
mixing, not the grid:** α_T = 0.001 / 0.01 / 0.1 m → 76.0 / 74.2 / 65.5 m vs Glover 97.0 m. The Pool & Carrera
(2011) factor δ* = δ(1 − (α_T/B)^(1/6)) brings it within −2.4 / +7.6 / +17 %; at α_T = 0.01 and Q = 0.25 / 0.5 / 1
m²/d: 130.1 / 74.2 / 35.4 m vs corrected 140.0 / 69.0 / 32.3 (−7 / +8 / +10 %) and sharp 195.5 / 97.0 / 47.0.
Report a sharp-interface estimate as an upper bound on the toe, not as the answer.

### P10 Steady state takes long

Tested: wedge toe 63 m at 920 d, 74.18 m at 3650 d, 74.25 m at 7300 d
(n·B·x_toe/Q = 890 d). Lens: still deepening after 12 000 d. Save C over time and show the toe has stopped moving.

### P11 Density lags one time step; keep the buoyancy Courant number small

MF6 solves GWF, then GWT, once per
step: tested, the saved `.rho` equals EOS(C of the *previous* step) exactly (max difference 0.0 kg/m³).
Transient Henry (fresh start, toe at 0.02 d): 1.5451 / 1.5458 / 1.5527 / 1.5742 / 1.6124 m with 2000 / 200 / 20 /
5 / 2 steps. Worse, a **stable** column (dense water below) develops spurious convection when
Cr_b = (K·Δρ/ρ0/n)·Δt/Δz is large: Ra = 1000 stable box, Sh = 1.000 at Cr_b = 19 and 38, 4.74 at 57, 10.75 at 76,
16.9 at 190. The thermal wrong-sign case (§1) showed Nu 1.26 at Δt = 1 d and 1.00 at 0.05 d. Keep Cr_b ≲ 20
(≲ 1 for an accurate transient). Steady answers do not depend on Δt (Henry 500 vs 10 steps: 1.4140 vs 1.4141).
`check_buy.py` reports the last-step lag max|ρ − EOS(C_end)| (template wedge: 1.02 kg/m³ = 4 % of Δρ in the
outflow gap, where C still flickers step to step; 4× smaller steps gave 0.30 kg/m³ and the same toe).

### P12 VSC: K is the conductivity at `cviscref`, and the linear law is in viscref units

K_cell =
K·viscref/μ(C or T). Tested (`vsc` mode, K = 10 m/d at 20 °C): 10 °C aquifer → Q = 0.157 vs 0.204 m³/d without VSC
(−23 %); after 50 °C water fills the column → 0.376 (+84 %), a 2.4× change. So set `cviscref` to the temperature
at which K was measured, or the whole run is off by μ(T_ref)/μ(T_field). NONLINEAR: viscref cancels (ratio only).
LINEAR: μ = viscref + dviscdc·(C − cviscref), so both must share units. Tested on Henry with salinity VSC:
viscref 8.904e-4, dviscdc 1.923e-6 → toe 1.4150 (+1.0 %); **viscref left at its default 1.0** → 1.4011 (no
effect, silent); dviscdc 1.923e-3 (a cP-per-kg/m³ slip) → μ_sea = 77× → no intrusion at all, silent.
The flow through the `vsc` column matches the series resistance Σ w·Δx·μ(T_i)/(K·viscref) from the simulated T
within 0.9 % (the residual is the one-step lag).

### P13 Never set the solution-group MXITER > 1 on MF6 6.8.1

It adds GWF↔GWT Picard iterations per step in
principle. Tested (transient Henry, 200 steps): MXITER = 2 or 5 → toe 1.4506 instead of the dt-converged 1.5451,
domain salt mass 3.03 vs cumulative storage 1.51 (mass is created) while the .lst prints PERCENT DISCREPANCY
0.00; steady results are unchanged (1.4010). flopy 3.11 cannot set it anyway (`sim.name_file.mxiter = 2` →
MFDataException); it takes a hand edit of mfsim.nam. Control the lag with Δt (P11). The checker FAILs MXITER > 1.

### P19 Follow a stated sea-boundary convention; near the toe report both

bench3 HSP01 (`review/run_failures.md`): the agent used the face GHB of P5 (sea level at every depth,
aux C 35, boundary at x = 600 m); the reference and the bare run used CHD at 0 m in the last column (cell
centre 597.5 m, density of the cell's own C). For a gallery at x = 420–425 m, right at the wedge toe, that
sub-cell choice alone moved the pumped chloride at year 10 from 281.50 (CHD) to 224.61 mg/L (face GHB),
both ways reproduced to 4 digits, and removed the 250 mg/L crossing (7.244 yr vs never). A CHD sea needs a
saline start: from C = 0 it never salinised. Rules: when the request names the representation
("specified-head / constant-head cells in the last column"), use exactly that (CHD there, start from
C_sea); otherwise P5 (GHB on the face) stands. When the answer sits near the toe, run the other
representation as a sensitivity and report both.

## Loud: MF6 stops with an error

### P14 Absurd density

(C in mg/L with DRHODC 0.7, ρ up to 25 500) → "Simulation convergence failure" at step 8.
A too-loose flow IMS (dvclose 1e-1, rclose 10) → convergence failure at step 302.

### P15 BUY species not coupled

(modelname typo "transx", or a flow-only run for FMI) → "Buoyancy Package does
not have a concentration set for species 1. One or more model names may be specified incorrectly in the
PACKAGEDATA block or a gwf-gwt exchange may need to be activated." (reported for flow.buy). The same for a GWE species.

### P16 CG on the transport IMS

(flopy `complexity="SIMPLE"` default) → "MODEL **TRANS** PRODUCES AN ASYMMETRIC
COEFFICIENT MATRIX, BUT THE CONJUGATE GRADIENT METHOD WAS SELECTED". The flow IMS accepted CG with BUY and gave
the same toe (1.4010); the template uses BICGSTAB for both.

### P17 GWE CND with `alh` but no `ath1`

→ "If dispersivities are specified then ALH and ATH1 are required",
blamed on **flow.npf** (the file name in the message is wrong; the fix is in the GWE CND package).

### P18 IMS order

as in gwt-builder P10: create the GWF IMS object before the GWT/GWE one.

## Note

Always `run_simulation(silent=True, report=True)` and print the buffer tail on failure.

## Sizing and check notes

- Toe estimate δKB²/(2Q) (upper bound, P9); time to steady ≈ 3·n·B·x_toe/Q (P10); Δz ≤ B/40 near
  the interface; Δt from Cr_b ≲ 20 (P11) and the usual Courant ≤ 1; grid Pe = Δx/α_L ≲ 2 or state it.
- Direct check_buy.py calls (exit 1 on any FAIL; check_all.py runs the first line and lists the rest):
  ```bash
  python scripts/check_buy.py WS --cmin 0 --cmax 35                          # always: budgets, bounds, wiring, EOS
  python scripts/check_buy.py WS --cmin 0 --cmax 35 --henry 1.38             # Henry toe (standard a=0.2637, b=0.1)
  python scripts/check_buy.py WS --cmin 0 --cmax 35 --wedge Q K B X_COAST    # Glover + Pool-Carrera toe, GH depth
  python scripts/check_buy.py WS --cmin 0 --cmax 35 --sherwood 2.651         # convect, Ra = 100 (Ra < 39.5: 1)
  python scripts/check_buy.py WS --gwe heat --cmin 10 --cmax 50 --vsc        # VSC column vs series resistance
  python scripts/selftest.py --exe PATH_TO_MF6                               # all modes + 3 negative controls
  ```
- Template results: henry 1.4010 m (+1.5 % vs 1.38, tol 3 %); wedge 74.24 m vs corrected Glover
  68.97 m (+7.6 %, tol 10 %; sharp 96.98, −23 %); convect Sh 2.829 (+6.7 %, tol 8 %; Ra = 30:
  1.0000); vsc 0.88 % (tol 2 %). The wiring checks catch P2–P4, P6 and P13, which MF6 accepts silently.
