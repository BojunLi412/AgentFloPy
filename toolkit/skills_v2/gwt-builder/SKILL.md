---
name: gwt-builder
description: Build, run and check MODFLOW 6 passive solute transport (GWF + GWT) models in FloPy — plumes, tracers, breakthrough curves, CNC/SSM sources, contaminated wells or recharge. Not for density-dependent flow (BUY/salinity feedback, use buy-builder), heat (use gwe-builder) or pathlines (use prt-builder).
---

# GWT builder

Start from `reference/gwt_template.py` (MF6 6.8.1, flopy 3.11): a verified GWF + GWT
model with four source modes, passing `scripts/check_gwt.py` including a 1D analytical
comparison. Build the flow part with gwf-builder. Evidence for every pitfall: `details.md`.

## 1. Choose

| The user says | Implement as | Notes |
|---|---|---|
| "water entering from the left has C = 1" | inflow boundary `CHD`/`GHB` with `auxiliary=["CONCENTRATION"]` + SSM `("CHD-1","AUX","CONCENTRATION")` | concentration enters only with inflow; outflow leaves at the cell concentration |
| "boundary held at C = 1", "constant-concentration source" | `CNC` on those cells | mass enters or leaves by dispersion even with no flow; a forcing condition, not inflow |
| "a plume already exists", "spill at t = 0" | `ModflowGwtic(strt=array)` | no boundary source; total mass should decline only through outflow |
| "injection well at 1 mg/L" | `WEL` with a positive Q + aux CONCENTRATION + SSM entry | a pumping well (Q < 0) removes mass at the cell concentration and needs no aux |
| "contaminated recharge" | `RCH` aux CONCENTRATION + SSM entry | the same trap as WEL applies (P1) |
| a source mode is not stated | **ask** | do not guess between CNC and SSM; they give different mass fluxes |
| any 2-D / 3-D transport (plan view, section, wells) | DSP with XT3D on (the default: no `xt3d_off`) | xt3d_off drops the cross-dispersion of oblique flow: +13 / +18 % in step 2b (P14) |
| "effective diffusion coefficient tau x D0" | `diffc` = that pore-water value (MF6 multiplies by porosity itself) | divide by porosity only for a bulk / medium coefficient (buy P7) |
| a load given as a compound ("20 t/yr NaCl", "kg KNO3") | convert to the modelled species: `units.py "20 t/yr NaCl" "g/d Cl"` | 1 t NaCl = 0.607 t Cl (step 2b HTR04: +8.8 %) |

## 2. Pitfalls

Tested on MF6 6.6.2 and re-verified on MF6 6.8.1 / flopy 3.11.0.

- **P1 Silent. Every inflow package needs an SSM entry with matching `pname` and aux name.** A WEL at C = 1 left out of SSM gave C = 0 everywhere; RCH left out added zero mass (details.md P1).
- **P2 Silent. Convert every input to the model time unit.** With DAYS: K in m/d, `diffc` in m²/d (m²/s × 86400), Q in m³/d; "a second well" is not a unit (details.md P2).
- **P3 Silent. `ModflowGwtadv` defaults to UPSTREAM; use `scheme="TVD"`.** NRMSE 4.6 % UPSTREAM vs 1.1 % TVD at x = 9.5 m; both pass the check (details.md P3).
- **P4 Silent. Keep grid Pe = Δx/α_L ≤ about 2 and Courant v·Δt/Δx ≤ 1.** Above that the front smears or oscillates with no error; refine or state it (details.md P4).
- **P5 Silent. The plume moves at v = q/θ, not the Darcy flux.** Use the MST `porosity` for arrival times and run length (details.md P5).
- **P6 Silent. Match the analytical solution to the source type.** CHD/WEL+SSM is a flux inlet (`--inlet flux --x0 0`), CNC is Dirichlet (`--x0 Δx/2`); Ogata-Banks on CHD+SSM gave 12.6 % vs 4.9 % at 0.5 m (details.md P6).
- **P7 Silent. GWT DIS must match GWF DIS exactly; MF6 does not check.** GWT delr 2× ran with 0 % discrepancy; only `--ogata` caught it (NRMSE 37 %) (details.md P7).
- **P8 Silent. flopy fills in defaults for anything you omit.** DIS defaults to `nrow=2, ncol=2`, IC `strt` to 0 or 1; pass every dimension and array (details.md P8).
- **P9 Silent. Set `printrecord=[("BUDGET","ALL")]`.** Otherwise only the last step of each period is printed and checked (details.md P9).
- **P12 Silent. "Vertical transverse dispersivity" of a horizontal plume is DSP `ath2`, not `atv`.** `ath2` defaults to `ath1`, `atv` acts only on vertical flow: C 5 m above a source 0.324 (atv only) vs 0.150 (ath2 = 0.1); bench3 MTR01, HPK08; audit WARNs (details.md P12).
- **P13 Silent. An outlet CHD/GHB can become an inlet: give every inflow its concentration on purpose.** Wells drew 40 % of their water in through the east CHD: C 0 (template placeholder) 12.47 vs ambient 3.0 17.81 mg/L; list each inflow and its C (details.md P13).
- **P14 Silent. Keep DSP XT3D on in 2-D / 3-D models (no xt3d_off).** xt3d_off drops the cross-dispersion terms of flow oblique to the grid: step 2b HTR01 +13 %, HTR02 +18 %, MTR05 -6 %, each reproduced exactly with xt3d_off (details.md P14).
- **P10 Loud. Create the GWF IMS before the GWT IMS.** mfsim.nam follows creation order: "the IMS specified for GWF must be listed in mfsim.nam before the IMS for GWT" (details.md P10).
- **P11 Loud. One simulation: `ModflowGwfgwt` exchange; FMI needs NPF `save_saturation` and `save_specific_discharge`.** Without saturation: "Saturation not found in budget" (details.md P11).

Always call `run_simulation(silent=True, report=True)` and print the buffer tail on failure.

## 3. Workflow

1. **Restate** in one block: domain and grid, flow drivers, porosity, α_L/α_T/diffc (in m
   and d, P2), the source mode from §1, duration, requested output (map, profile, or
   breakthrough at a point), and every assumption.
2. **Size it:** v = K·i/θ (P5); duration ≈ 1.5 × x/v for a breakthrough; Δx for Pe and
   nstp for Courant ≤ 1 (P4).
3. **Copy the template** with the mode that fits: `chd_aux` (inflow carrying C), `cnc`
   (fixed C), `plume` (initial plume) or `well` (injection). Keep the P-numbered
   `PITFALL` comments that still apply.
4. **Check:** `python skills_v2/tools/check_all.py WS`, then with `--pass "gwt:ARGS"`:
   `--cmin 0 --cmax C_SOURCE` (always), and for a 1D continuous source
   `--ogata X V ALPHA_L C0 [DIFFC]` with `--inlet flux` (CHD/WEL+SSM, `--x0 0`) or
   `--inlet dirichlet --x0 Δx/2` (CNC) (P6; commands in details.md Notes).
   A FAIL is a finding to report or fix; never drop it.
5. **Read results** with `skills_v2/tools/mf6_read.py`: `value_at` / `series_at` with
   `text="CONCENTRATION"`, `time_to_threshold(t, c, 0.5*C0)` or `time_to_reach` for
   arrival, `budget_term(lst, term, t0, t1, package=...)` for mass in/out,
   `pumped_concentration(ws, "WEL-1")` for C of extracted water.
6. **Report:** arrival of C/C0 = 0.5 vs x/v, whether spreading is α_L·v or diffc
   dominated, mass-balance quality, numerical limits (Pe, Courant, domain edge reached).

## 4. Hand-offs

- Flow part → gwf-builder. Salinity or density feedback, saltwater intrusion, brine →
  buy-builder. Temperature or heat → gwe-builder. Travel paths, capture zones → prt-builder.
- Solute in wells, streams, lakes, unsaturated zone → maw-builder (MWT), sfr-builder
  (SFT), lak-builder (LKT), uzf-builder (UZT). DISV grids → disv-builder.
- Sorption or decay: MST supports `sorption=` and `first_order_decay`. Add them only
  when asked, and state the parameters.
