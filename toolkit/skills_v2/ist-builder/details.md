# IST builder: details

Evidence for every pitfall in SKILL.md §2 (same numbers), plus longer notes. All tested on
MF6 6.8.1 / flopy 3.11.0.

**Template:** `reference/ist_template.py`, six modes, each passing `scripts/check_ist.py` with the
analytical option that fits; `scripts/selftest.py` runs them all, eight negative controls
(`--variant`, each must FAIL) and the reader tests of `tools_ist.py`.

**Column setup behind most numbers (modes pulse, sorbdecay, backdiff, kinetic):** 200 cells × 0.1 m,
1 m² section, confined, WEL inflow 0.1 m³/d in column 0 (flux inlet, aux C + SSM), CHD outlet;
bulk porosities θm = 0.2, θim = 0.1 (total 0.3), volfrac 0.4 → MST porosity 0.3333, IST porosity
0.25; ζ (zetaim) = 0.005 1/d; α_L = 0.1 m; TVD; Δt = 0.1 d (Courant 0.5); observation x = 10.05 m.
`pulse`: C0 = 1 for 10 d, 200 d run. `sorbdecay`: step C0 = 1, ρb = 1600 kg/m³, Kd = 1e-4 m³/kg,
λ = 0.01 / λs = 0.005 1/d (mobile), 0.02 / 0.01 1/d (immobile). `backdiff`: Cm = Cim = 1 at t = 0,
clean inflow. `kinetic`: see Notes.

**src setup:** 101 × 61 cells of 1 × 0.5 m, layer 1 (10-12 m) above the water table (dry), layer 2
(0-10 m) confined aquifer, q = 0.1 m/d along +x, θ = 0.25, α_L = 1, α_T = 0.1 m, SRC 1000 g/d
(1 kg/d) at x = 20.5, y = 15.25 m, 100 d. **compare setup:** 1D, 100 × 0.5 m, θ = 0.25,
q = 0.1 m/d, source at x = 10.25 m, 1 g/d intended, 100 d.

**Units:** m, d, g; C in g/m³ = mg/L. zetaim, decay in 1/d; SRC smassrate in g/d; bulk density in
kg/m³ with Kd in m³/kg (ρb·Kd dimensionless).

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 MST and IST porosities are per DOMAIN volume, not per cell volume

MF6 (≥ 6.4) splits the cell: the immobile domain is `volfrac` of the cell volume, the mobile domain
`1 − Σ volfrac`. MST `porosity` = mobile pore volume / mobile-domain volume, IST `porosity` =
immobile pore volume / immobile-domain volume. So

    θm (bulk) = MST porosity × (1 − Σ volfrac)       θim (bulk) = IST porosity × volfrac

Verified: the MF6 breakthrough matches the Laplace solution with θm = 0.2, θim = 0.1 (NRMSE 0.50 %)
and the mass in the arrays (`θ × C × V`) equals the budget (pulse mode at 10 d: 1.0000 g in, 1.0000 g
stored, 9.9 % of it immobile).

Tested (variant `bulk_porosity`: the bulk values 0.2 / 0.1 typed as MST / IST porosity with volfrac
0.4 → effective θm = 0.12, θim = 0.04): peak 0.7593 at 18.50 d instead of 0.6036 at 25.50 d; mean
arrival 21.29 vs 35.45 d; spread (std) 8.95 vs 20.81 d; NRMSE 14.0 %. An earlier setup (volfrac 0.5,
ζ = 0.1, x = 5 m, 5-d pulse) with MST porosity = the TOTAL porosity 0.3 plus an IST: mean arrival
15.2 vs 17.7 d (NRMSE 8.1 %). Detect: `--thm THETA_M --thim THETA_IM` in check_ist.py.

### P2 `volfrac` must be below 1; volfrac = 1 is accepted

MF6 does not reject volfrac = 1.0 (the mobile domain has zero volume) or an IST porosity above 1.
Tested (step input, volfrac 0.5 setup, x = 3 m): volfrac 1.0 ran with Normal termination, t50 4.98 d
vs 8.63 d with 0.5; IST porosity 1.5 ran (t50 24.68 d). volfrac 1.2 stopped with only "Simulation
convergence failure" (no word about volfrac). An IST porosity above 1 is legitimate only for the
kinetic-sorption mapping (Notes).

### P3 zetaim is a first-order coefficient per CELL volume, in 1/d

The transfer term is `zetaim × (C − Cim)` per unit cell volume: the α of van Genuchten & Wierenga
(1976) and of MT3DMS dual-domain transport. Verified: the Laplace solution with α = zetaim fits
(NRMSE 0.67 %); α = zetaim × volfrac gave 3.1 % and α = zetaim × θim 13 % (volfrac 0.5 setup).

- A value in 1/s not converted (variant `zeta_seconds`, 0.005/86400): no exchange at all; peak 0.8866
  at 25.20 d (no-IST shape), mean 25.35 vs 35.45 d, NRMSE 5.8 %.
- The immobile relaxation rate α/θim ("Cim relaxes at 0.05 1/d") typed as zetaim (variant `zeta_k`,
  0.05 instead of 0.005): peak 0.5002 at 32.90 d vs 0.6036 at 25.50 d, std 8.39 vs 20.81 d,
  NRMSE 10.3 %. The mean arrival (35.50 vs 35.45 d) does NOT change with ζ: only the spread and the
  tail reveal a wrong rate. Also: ω = αL/q (dimensionless Damköhler number) is not zetaim.

Detect: `--zeta` (compares the input) and `--mim ... --pulse` (spread).

### P4 IST sorption and decay are separate from MST and need their own rates

MST decay does not act on the immobile domain; IST reads its own `decay`, `decay_sorbed`,
`bulk_density`, `distcoef`, `sp2` (no defaults from MST). MF6 insists that both packages switch
decay and sorption on together (P15), which invites "switch it on with rate 0". Tested (variant
`ist_decay0`, IST decay = decay_sorbed = 0 while the immobile water decays at 0.02 1/d): plateau
C(10 m, 200 d) 0.7728 vs 0.6534 (+18 %), NRMSE 7.9 %. Step-input test without sorption (λ = 0.02
1/d, x = 3 m): mobile-only decay 0.8863, immobile-only 0.9425, both 0.8355, each equal to the
Laplace solution (0.8862 / 0.9425 / 0.8355). Detect: `--decay-im LAM [LAMS]`.

### P5 bulk_density is per DOMAIN volume: give the aquifer ρb to both packages

MST `bulk_density` is solid mass per mobile-domain volume, IST per immobile-domain volume, so for a
uniform solid both equal the aquifer ρb. Verified (volfrac 0.5 setup): the Laplace solution with
ρb·(1 − f) and ρb·f per cell volume fits at NRMSE 0.08 %; reading them per cell volume misfits by
7-15 %. Tested (variant `rho_split`, ρb pre-multiplied by the fractions, 960 / 640): plateau
0.6780 vs 0.6534, NRMSE 4.9 % (passes a 5 % tolerance, fails the 2 % one). Detect: `--rhob`.

### P6 The GWT IC is the mobile domain only; the immobile start is IST `cim` (default 0)

An old plume that has diffused into the matrix needs `cim` in IST. Without it MF6 only writes to
the .lst: "Warning. Dual domain is active but initial immobile domain concentration was not
specified. Setting CIM to zero." Tested (variant `no_cim`, backdiff mode, Cm0 = 1, Cim0 = 1
intended): initial mass 4 g instead of 6 g (−33 %), late tail C(10 m, 200 d) 7.34e-5 vs 2.89e-4
(−75 %), NRMSE 8.7 %; mass flushed 3.997 vs 5.993 g. The back-diffusion tail is exactly what goes
missing. Detect: `--cim0` and check_ist's default WARN (mobile strt ≠ 0 but no cim).

### P7 The .ucn is the mobile concentration; the immobile one needs `cim_filerecord`

Without `cim_filerecord` no immobile file is written. With it, the file has text "CIM" and is
written whenever OC saves CONCENTRATION. The model budget holds only the transfer term IMMOBILE
DOMAIN, not the immobile storage. Tested: at the end of the pulse run 64.3 % of the dissolved mass
still in the column is immobile (backdiff at 200 d: 65.7 %); a plume mass from the .ucn alone misses
it. Read with `immobile_concentration`, `immobile_series_at` or `mass_inventory` (tools_ist.py), or
`mf6_read.value_at(ws/trans.cim, grb, x, y, text="CIM")` (tested identical to the raw record).

### P8 The IST binary budget file stays empty

`budget_filerecord` + `save_flows=True` in IST gave a 0-byte file on MF6 6.8.1 (flopy then raises
"file is empty"). The IST budget (STORAGE-AQUEOUS, STORAGE-SORBED, DECAY-AQUEOUS, DECAY-SORBED,
MOBILE-DOMAIN) is in `budgetcsv_filerecord` and in the .lst table "MASS BUDGET FOR <IST pname>"
(needs OC printrecord BUDGET). Tested: `ist_budget(ws, "DECAY-*")` from the .lst −3.4237 g = the
CSV integral −3.42367 g (sorbdecay). Immobile decay is not in the model budget table at all.

### P9 SRC `smassrate` is mass per time in the mass unit of C

With C in mg/L = g/m³ the rate is in g/d: a spill of 1 kg/d is 1000. Never a concentration.
Tested (variant `kg`, 1 typed for 1 kg/d): 100 g entered instead of 100 000 g, C 10 m downstream
0.2793 vs 279.28 g/m³ (1000× low), Normal termination. Detect: `--mdot 1000`.

### P10 SRC adds mass without water

SRC needs no flow and adds no water, so nothing limits the cell concentration. Tested (compare
`noflow`: no flow, no diffusion): SRC 1 g/d for 100 d → 100 g in and C = 800 g/m³ in the source cell
= Ṁt/(θV) = 100/(0.25 × 0.5) exactly. With flow the downstream plateau is Ṁ/Q_through: 1/0.1 = 10
g/m³ (tested 10.000). A plume that looks far too concentrated near an SRC in a stagnant zone is this.

### P11 SRC has no concentration column; an aux only multiplies with `auxmultname`

Tested (1D, 1 g/d, 100 d): `auxiliary=["CONCENTRATION"]` with value 5 and no auxmultname: ignored,
100 g in, source C 10; with `auxmultname="CONCENTRATION"`: the rate is multiplied, 500 g in, C 50.
check_ist.py warns about an unused CONCENTRATION aux and includes the multiplier in check 6.

### P12 SRC, CNC and WEL+SSM give different mass fluxes

Same intent ("1 g/d at x = 10.25 m", compare mode, 100 d):

| source | mass in (g) | C 10 m downstream | no flow (variant `noflow`) |
|---|---|---|---|
| SRC 1 g/d | 100.0 | 10.00 | 100 g in, source cell 800 g/m³ |
| CNC C = Ṁ/q = 10 | 101.9 (set by flow + dispersion) | 10.00 | **0 g** (nothing carries it away) |
| WEL 0.01 m³/d at 100 g/m³ + SSM | 100.0 | 9.091 (adds water) | 100 g, cell 97.79 g/m³ |

CNC fixes a concentration, not a mass rate; WEL+SSM adds water (mound, dilution). Use SRC for a known
mass loading, CNC for a known concentration, SSM for water that carries solute (gwt-builder).

### P13 A CNC cell's content is not in the budget

The mass that fills a CNC cell to its fixed C appears in no budget term, so a mass inventory from
the arrays differs from the budget by it. Tested (compare cnc): 95.127 g in the arrays vs 93.877 g by
the budget (+1.23 %) = the CNC cell content 10 × 0.25 × 0.5 = 1.25 g. `mass_inventory(...,
exclude_cnc=True)` (used by check_ist) leaves CNC cells out.

### P14 An SRC in a dry cell takes no mass (standard flow formulation)

The template's vadose layer 1 is dry. Tested (variant `dry_src`, SRC in layer 1 above the aquifer):
SRC mass in 0 of 100 000 g, C = 0 everywhere, Normal termination; the only messages are the GWT
"DRY CELL ENCOUNTERED ... RESET AS INACTIVE" lines printed for every dry cell with or without an
SRC. With NEWTON (1D two-layer test) the same source made the GWT solution fail ("Solution 2 did not
converge", loud). `highest_saturated=True` moves the loading to the highest saturated cell below:
100 000 g, C identical to the source in layer 2 (279.2750 g/m³ at +10 m). Detect: check_ist default
check 6 (SRC mass = rate × time) FAILs.

## Loud pitfalls (MF6 stops with an error)

### P15 Sorption and decay must be switched on identically in MST and IST

"DECAY must be activated consistently between the MST and IST Packages. Activate or deactivate DECAY
for both Packages." and "Activate or deactivate SORPTION for both Packages. If activated, the same
type of sorption (LINEAR, FREUNDLICH, or LANGMUIR) must be specified in the options block of both the
MST and IST Packages." Tested: MST decay with IST none, IST decay arrays without the IST keyword, IST
sorption only, MST sorption only: all stop. Then give IST its own rates (P4).

### P16 IST first-order decay requires DECAY_SORBED even without sorption

Tested (no sorption anywhere, IST `first_order_decay` + `decay`): "DECAY_SORBED not provided in
GRIDDATA block but decay and sorption are active" (misleading: sorption is off). Pass
`decay_sorbed=0.0`; without sorption it is ignored (0.0 and 1.0 gave the same C = 0.8355). MST did
not need it. `first_order_decay` without `decay`: "DECAY must be specified in GRIDDATA block".

### P17 IST porosity, volfrac and zetaim are required; zetaim ≥ 0

Tested messages: "immobile domain POROSITY was not specified", "immobile domain VOLFRAC was not
specified ... a new requirement for MODFLOW versions later than version 6.4.1" (old scripts without
volfrac fail), "dual domain mass transfer rate (ZETAIM) was not specified". zetaim = −0.1: only
"Simulation convergence failure". volfrac 1.2: the same (P2).

### P18 SRC in an inactive cell stops MF6

idomain 0 at the source: "Cell is outside active grid domain: (1,1,21)" while reading the SRC file.
A dry cell is not caught this way (P14).

## Notes

### Analytical check commands

```bash
python skills_v2/ist-builder/scripts/check_ist.py WS                         # default checks
# intended parameters (catch P1, P3-P6, P9):
... --thm 0.2 --thim 0.1 --zeta 0.005 [--rhob 1600] [--decay-im 0.02 0.01] [--cim0 1] [--mdot 1000]
# 1D column (flux inlet at x0) vs the Laplace-domain mobile-immobile solution; --pulse adds moments:
... --mim 10 1 --pulse 10          # pulse mode: NRMSE 0.50 %, mean 35.43 vs 35.45 d, std 20.57 vs 20.81 d
... --mim 10 1                     # sorbdecay 0.21 %, kinetic 0.25 %
... --cim0 1 --mim 10 0            # backdiff (clean inflow, contaminated start) 0.32 %
# SRC in 2D uniform flow vs Wilson & Miller (1978):
... --point 30.5 15.25 40.5 15.25 30.5 17.25   # src mode: NRMSE 0.93 %, 0.75 %, 2.3 % (off-axis, 4 cells across)
```

`--mim` solves, in the Laplace domain and inverted with the fixed Talbot method,
θm Rm ∂C/∂t + θim Rim ∂Cim/∂t = θm D C'' − q C' − km C − kim Cim,
θim Rim ∂Cim/∂t = ζ (C − Cim) − kim Cim, semi-infinite, flux inlet v C0 = v C − D C' at x0,
uniform initial Cm0, Cim0 (van Genuchten & Wierenga 1976 with decay). Rm = 1 + ρb(1−f)Kd/θm,
Rim = 1 + ρb f Kd/θim, km = λθm + λs ρb(1−f)Kd, kim likewise. The Talbot inverse with ζ = 0 matches the
flux-inlet solution of gwt-builder's check_gwt.py to 6.6e-5 (θ = 0.25, x = 10 m, 1-80 d). Tolerance 2 % of max(C0, Cm0, Cim0); passing runs are ≤ 0.5 %.

Moments (pulse of length T0, resident concentration, no decay):
mean = Θ(x + α_L)/q + T0/2 with Θ = θm Rm + θim Rim (the TOTAL capacity);
var = 2(x + α_L)(β/q + α_L Θ²/q²) + 3α_L²Θ²/q² + T0²/12 with β = (θim Rim)²/ζ.
The peak arrives near the mobile-only time x θm/q (25.5 d here), the mean at the total-porosity time
(35.5 d), and the transfer rate sets the spread (β/q term: 406 of the 433 d² variance).
The check warns and skips the moments if less than 99 % of the pulse passed x.

### Kinetic (rate-limited) sorption as an IST domain

First-order kinetic sorption ρb ∂s/∂t = ρb k (Kd C − s) is the IST equation with Cim = s/Kd:
an immobile "domain" of capacity θim (bulk) = ρb Kd and zetaim = k ρb Kd. Template `kinetic`:
θ = 0.25, ρb Kd = 0.16, k = 0.05 1/d → volfrac 0.2, MST porosity 0.25/0.8 = 0.3125, IST porosity
0.16/0.2 = 0.8, zetaim 0.008 1/d; `--thm 0.25 --thim 0.16 --zeta 0.008 --mim 10 1` NRMSE 0.25 %.
The IST "porosity" here is a sorption capacity, not water (MF6 accepts > 1, P2). Two-site models
(equilibrium + kinetic sites) are not tested here: MST sorption then forces IST sorption on (P15).

### Budget table, signs and the mass balance check

Model budget: IMMOBILE DOMAIN IN = immobile → mobile, OUT = mobile → immobile (tested, volfrac 0.5
setup, 5-d pulse of 0.5 g, at 20 d: IN 0.2974, OUT 0.4640, net 0.1666 g in the immobile domain,
0.3334 g mobile). check_ist check 5 compares the
array inventory (mobile + immobile, aqueous + sorbed, from strt/cim at t = 0) with the cumulative
external terms plus MST decay plus IST decay (.lst): all template modes within 0.001 %.

### Solver closure

The GWF IMS uses dvclose 1e-6: with SIMPLE defaults the src mode (dry layer 1) had a −0.81 % flow
discrepancy. At late times, when the plume has left, rate discrepancies of 47-197 % at rates below
1e-4 of the peak (2.2e-8 g/d) are round-off; check_ist skips those steps (cumulative 0.00 %).

### check_all

The src mode's vadose layer is dry on purpose: check_gwf's dry-cell check needs
`--pass gwf:--allow-dry` there.
