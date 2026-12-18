---
name: ist-builder
description: Build, run and check MODFLOW 6 GWT dual-domain transport (IST, immobile storage and transfer) and mass sources (SRC) in FloPy — fractured or dual-porosity aquifers, breakthrough tailing, back-diffusion from low-permeability zones or matrix, rate-limited (kinetic) sorption, spills or loadings given as mass per time, choosing SRC vs CNC vs SSM. Load together with gwt-builder (transport basics) and gwf-builder (flow).
---

# IST builder

Template `reference/ist_template.py` (MF6 6.8.1, flopy 3.11.0), modes pulse, sorbdecay, backdiff,
kinetic, src, compare; each passes `scripts/check_ist.py` against a Laplace-domain mobile-immobile
solution + moments or Wilson-Miller. gwt-builder P1-P11 still apply. Evidence: `details.md`.

**Units:** m, d, g (C in g/m³ = mg/L). zetaim, decay 1/d; SRC rate g/d (1 kg/d = 1000); ρb kg/m³
with Kd m³/kg. **Porosities: state the BULK values (per cell volume) θm, θim, then convert (P1).**

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "fractured rock", "dual porosity", "matrix diffusion", "mobile-immobile" | MST (mobile) + IST: `volfrac` f, porosities θm/(1−f), θim/f, `zetaim` | template `pulse`; f = immobile share of the cell volume |
| "long tail in the breakthrough", "early peak, slow decline" | IST, fit zetaim to the spread (P3) | mean arrival does not depend on zetaim |
| "back-diffusion", "rebound after flushing", "old plume in clay lenses" | IST with `cim` = the matrix C (P6) | template `backdiff`; the GWT IC is the mobile domain only |
| "sorption and decay in both domains" | MST + IST, each with its own sorption/decay block (P4, P5, P15) | template `sorbdecay` |
| "rate-limited / kinetic sorption", "first-order sorption kinetics" | IST domain: θim = ρb·Kd, zetaim = k·ρb·Kd | template `kinetic` (details.md Notes) |
| "spill of X kg/d", "mass loading", "leaking drums, M per day" | `SRC`, rate in g/d | template `src`; adds mass, no water (P9, P10) |
| "source at C = 50 mg/L", "held at C" | CNC (gwt-builder) | mass flux set by flow + dispersion (P12) |
| "injected water at C", "contaminated recharge" | WEL/RCH aux + SSM (gwt-builder) | adds water (P12) |
| source at the surface above the water table | SRC in the saturated cell, or `highest_saturated=True` | never in a dry cell (P14) |
| θm, θim, volfrac, zetaim or the source type not stated | **ask** | tail and plume differ by factors |
| any 2-D / 3-D transport | DSP with XT3D on (no `xt3d_off`; gwt P14) | the column template is 1-D; do not copy xt3d_off |
| "effective diffusion coefficient tau x D0" | `diffc` = that pore-water value (MF6 multiplies by porosity) | as gwt section 1; buy P7 |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0; evidence in details.md)

- **P1 Silent. MST and IST porosities are per DOMAIN volume: θm = MST por × (1 − Σvolfrac), θim = IST por × volfrac.** Bulk 0.2/0.1 typed in: peak 18.5 vs 25.5 d, mean 21.3 vs 35.5 d, NRMSE 14.0 %; `--thm --thim` (details.md P1).
- **P2 Silent. volfrac must be < 1 but 1.0 is accepted.** volfrac 1.0: t50 4.98 vs 8.63 d, Normal termination; 1.2 only "convergence failure" (details.md P2).
- **P3 Silent. zetaim is 1/d per CELL volume (vG&W α), not 1/s and not α/θim.** 1/s unconverted: no exchange (mean 25.4 vs 35.5 d); α/θim: std 8.4 vs 20.8 d, mean unchanged (details.md P3).
- **P4 Silent. IST decay/sorption rates are separate from MST.** IST decay 0 (to satisfy P15): plateau 0.773 vs 0.653 (+18 %); `--decay-im` (details.md P4).
- **P5 Silent. bulk_density is per DOMAIN volume: give the aquifer ρb to both packages.** Pre-split 960/640: plateau 0.678 vs 0.653, NRMSE 4.9 %; `--rhob` (details.md P5).
- **P6 Silent. GWT IC sets the mobile domain only; immobile starts at IST `cim` (default 0).** No cim: tail C(10 m, 200 d) 7.3e-5 vs 2.9e-4 (−75 %), only a .lst Warning; `--cim0` (details.md P6).
- **P7 Silent. The .ucn is the mobile C; the immobile C needs `cim_filerecord` (text "CIM").** 64.3 % of the remaining dissolved mass was immobile at the end of `pulse` (details.md P7).
- **P8 Silent. The IST binary budget file stays empty (0 bytes); use `budgetcsv_filerecord` or the .lst IST table.** `ist_budget` DECAY −3.4237 g = CSV −3.42367 g (details.md P8).
- **P9 Silent. SRC `smassrate` is mass/time in the mass unit of C (g/d for mg/L).** 1 kg/d typed as 1: 100 g in instead of 100 000, C 0.279 vs 279.3 g/m³; `--mdot` (details.md P9).
- **P10 Silent. SRC adds mass without water; nothing caps the cell C.** No flow: 800 g/m³ = Ṁt/(θV) after 100 d; with flow C → Ṁ/Q = 10 g/m³ (details.md P10).
- **P11 Silent. SRC has no concentration column: an aux CONCENTRATION is ignored unless `auxmultname` (then it multiplies the rate).** Aux 5: 100 g, with auxmultname 500 g (details.md P11).
- **P12 Silent. SRC, CNC and WEL+SSM give different mass fluxes.** 1 g/d intent, 100 d: SRC 100 g, CNC 101.9 g (0 g with no flow), WEL 100 g but C 9.09 vs 10 (details.md P12).
- **P13 Silent. A CNC cell's content is outside the budget.** Array inventory 95.127 vs budget 93.877 g (+1.23 %); exclude CNC cells (details.md P13).
- **P14 Silent. An SRC in a dry cell takes no mass.** 0 of 100 000 g, Normal termination; NEWTON: GWT fails to converge; `highest_saturated=True`: 100 000 g (details.md P14).
- **P15 Loud. Sorption and decay must be switched on identically in MST and IST.** "DECAY must be activated consistently between the MST and IST Packages" (details.md P15).
- **P16 Loud. IST first-order decay needs `decay_sorbed` even without sorption.** "DECAY_SORBED not provided"; pass 0.0 (ignored: same 0.8355) (details.md P16).
- **P17 Loud. IST needs porosity, volfrac (new since 6.4.1) and zetaim; negative zetaim fails.** Old scripts without volfrac stop; zetaim −0.1: convergence failure (details.md P17).
- **P18 Loud. SRC in an inactive cell (idomain 0).** "Cell is outside active grid domain: (1,1,21)" (details.md P18).

## 3. Workflow

1. **Restate** in one block: θm, θim (bulk), volfrac and the converted MST/IST porosities (P1, P2),
   zetaim in 1/d and where it came from (P3), ρb, Kd, decay per domain (P4, P5), initial C in
   BOTH domains (P6), source type from §1 with the rate in g/d (P9-P12), grid and flow (gwt/gwf-builder).
2. **Size:** peak near x·θm/q, mean arrival Θ(x + α_L)/q + T0/2 with Θ = θm Rm + θim Rim; tail
   length ~ θim/zetaim; run until ≥ 99 % of a pulse has passed. Grid Pe, Courant as gwt-builder P4.
3. **Copy the template** mode that fits (pulse, sorbdecay, backdiff, kinetic, src, compare), keep
   `cim_filerecord`, `budgetcsv_filerecord`, OC `printrecord BUDGET ALL` and the PITFALL comments.
4. **Check:** `python skills_v2/tools/check_all.py WS`, then check_ist options through
   `--pass "ist:ARGS"` (or run `skills_v2/ist-builder/scripts/check_ist.py WS ARGS`):
   intended values `--thm --thim --zeta [--rhob --decay-im --cim0 --mdot]`, `--cmin --cmax`;
   1D column `--mim X C0 [--pulse T0] [--x0 X0]` (Laplace solution + moments); 2D SRC
   `--point X Y ...` (Wilson-Miller). src mode has a dry vadose layer: `--pass gwf:--allow-dry`.
5. **Read** with `skills_v2/tools/mf6_read.py` (`immobile_series_at` and the analytical solutions: `tools_ist.py`):
   `value_at`/`series_at(..., text="CONCENTRATION")` (mobile), `immobile_concentration(ws)`,
   `immobile_series_at(ws, x, y)` or `value_at(ws/trans.cim, grb, x, y, text="CIM")` (immobile),
   `mass_inventory(ws)` (mobile/immobile, aqueous/sorbed, `immobile_share`), `ist_budget(ws, term)`,
   `budget_term(lst, "SRC", t0, t1, package="SRC-1")` (mass by SRC), `src_expected_mass(ws)`.
6. **Report:** peak and mean arrival vs x·θm/q and x·θ/q, tail level, mass in each domain, SRC
   mass in vs rate × time, the check results and the analytical NRMSE.

## 4. Hand-offs

- Flow → gwf-builder; SSM, CNC, dispersion, TVD, analytical 1D without IST → gwt-builder.
- Heat → gwe-builder; IST is a GWT package (no dual-domain heat model is tested here: say so).
- Density effects of a strong source → buy-builder; DISV grids → disv-builder (check_ist tested on DIS only).
- Solute through wells, streams, lakes (MWT/SFT/LKT) → maw/sfr/lak-builder; SRC is a cell source only.
