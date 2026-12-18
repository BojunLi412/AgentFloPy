# GWT builder: details

Evidence for every pitfall in SKILL.md §2. Tested on MF6 6.6.2 and re-verified on
MF6 6.8.1 / flopy 3.11.0.

The template `reference/gwt_template.py` is a verified GWF + GWT model with four source
modes (`chd_aux`, `cnc`, `plume`, `well`); it passes `scripts/check_gwt.py`, including a
1D analytical comparison.

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 A flow package with inflow that is missing from SSM enters at C = 0

No warning is given. Tested: a WEL at C = 1 left out of SSM gave C = 0 everywhere. RCH
with aux C = 1 left out of SSM contributed zero mass. Every flow package that brings in
solute needs an SSM `sources` entry, and its `pname` and aux name must match exactly.
The same trap applies to WEL and RCH.

### P2 Units must be consistent with `time_units`

Everything is per model time unit. With DAYS: K in m/d (m/s × 86400), `diffc` in m²/d
(m²/s × 86400), Q in m³/d. Never infer the time unit from words like "second"
("a second well").

### P3 `ModflowGwtadv` defaults to UPSTREAM, which adds numerical dispersion

Tested (1D CHD+SSM case, x = 9.5 m, flux-inlet solution): NRMSE 1.1 % with TVD and
4.6 % with UPSTREAM. Use `scheme="TVD"` unless there is a reason not to. Both pass the
5 % `--ogata` tolerance, so the check cannot catch this.

### P4 Grid Péclet and Courant numbers

`Pe = Δx / α_L`. If it is above about 2, the front is smeared or oscillates. Refine the
grid or state the limitation. Keep the Courant number `v·Δt/Δx` ≤ 1 for accuracy (the
implicit solve won't fail above 1, it just gets less accurate).

### P5 Seepage velocity is not Darcy flux

The plume moves at `v = q/θ`. Use the MST `porosity` when you estimate arrival times or
choose the simulation length.

### P6 Match the analytical solution to the source type

CHD/WEL+SSM inflow is a flux (third-type) inlet at the inflow face: `--inlet flux --x0 0`
(the default). CNC fixes C at the cell centre: `--inlet dirichlet --x0 Δx/2`
(Ogata-Banks). Comparing a CHD+SSM run with Ogata-Banks makes a correct model look wrong
near the source (tested: NRMSE 12.6 % at 0.5 m, 5.1 % at 5.5 m, vs 4.9 % and 1.8 % with
the flux solution).

### P7 GWT DIS must match GWF DIS exactly (same shape, delr, delc, top, botm)

MF6 does not check this. Tested: GWT `delr` = 2× the GWF value still gave Normal
termination and a 0 % discrepancy in both models; only the Ogata-Banks check caught it
(NRMSE 37 %). Build both DIS packages from the same variables.

### P8 flopy fills in defaults for anything you omit

`ModflowGwfdis` and `ModflowGwtdis` default to `nrow=2, ncol=2`, and `IC` defaults to
`strt` = 0 or 1. MF6 then runs a different model than the one you meant. Pass every
dimension and array explicitly.

### P9 Budget printing

Without `printrecord`, MF6 still prints the budget for the last time step of each
stress period, so a single final check is possible. Use
`printrecord=[("BUDGET","ALL")]` to check every step.

### P12 "Vertical transverse dispersivity" is `ath2`, not `atv`

MF6 DSP (and GWE CND): `ath1` spreads a plume that moves along x in y; `ath2` spreads it in z and
**defaults to `ath1`**; `atv` is the transverse dispersivity *when the flow is vertical* and defaults to
`ath2`. The hydrogeological α_TV of a horizontally moving plume (MT3DMS TRPV) is therefore `ath2`.
Tested (`tools/audit_evidence/exp_dsp_ath2.py`, MF6 6.8.1: vertical section of 100 × 5 m columns and
20 × 1 m layers, q = 0.1 m/d, n = 0.3, CNC C = 1 in layers 10–11 of column 3, 1000 d, TVD; alh 10, ath1 1):

| DSP input | C 5 m above the source, x = 252.5 m | vertical spread σz |
|---|---|---|
| atv = 0.1, ath2 not set | 0.324 | 5.77 m |
| ath2 = 1 (= ath1) set explicitly | 0.324 (identical) | 5.77 m |
| ath2 = 0.1, atv = 0.1 | 0.150 | 5.37 m |
| ath2 = 0.1, atv not set / atv = 1.0 | 0.150 (identical: atv unused) | 5.37 m |
| ath2 = 0.1, ath1 = 0.01 (one-row section) | 0.150 (identical: no y) | 5.37 m |

bench3 (`review/run_failures.md`, `shared_failures.md`): MTR01 both arms gave the vertical 0.01 m to
`atv` only (110.9 vs 228.5 µg/L); HPK08 agent 2.838 vs 2.437 mg/L and 21.6 vs 27.8 yr; only 6 of 14 Opus
runs put the vertical value into `ath2`. Fix: `ath2 = atv =` the vertical value; write all five
(`alh, alv, ath1, ath2, atv`). Detect: `tools/audit_defaults.py` rule dsp-ath2 WARNs when ATV is set, ATH2
is unset or equals ATH1, and ATV ≠ ATH1 (run by check_all).

### P13 An outlet boundary can become an inlet

bench3 HTR07 (`review/run_failures.md`): wells pumping 4906 m³/d near the east CHD drew 1973 m³/d (40 %)
in through it. The `0.0` the template puts on the outlet column then became an inflow concentration:
east C = 0 gave 12.47 mg/L (NO3) in the pumped water, the ambient 3.0 gave 17.81 (+43 %). The text did not
say which; the choice decides the answer and must be made on purpose and stated. Fix: give every CHD,
GHB and RIV the concentration of the water it would let in (ambient or source), and list each inflow
source with its share of the water and its C in the restatement. Detect: audit rule ssm-ledger WARNs when
≥ 10 % of the boundary inflow enters through cells whose aux is 0 while other cells of that package carry
> 0 and the IC there is > 0.

## Loud pitfalls (MF6 stops with an error)

### P10 Each model needs its own IMS, and the flow IMS must be listed first

In flopy the order in `mfsim.nam` follows the order the `ModflowIms` objects are
*created*, not the order of the `register_ims_package` calls, so create the GWF IMS
first. MF6 reports "the IMS specified for GWF must be listed in mfsim.nam before the IMS
for GWT". Don't patch `mfsim.nam` by hand.

### P11 Coupling: exchange in one simulation, FMI for an earlier flow run

Within one simulation, use the `ModflowGwfgwt` exchange. Use `FMI` only when the flow
comes from a separate, earlier run: pass the `.hds` and `.cbc` paths, and the GWF NPF
must have `save_saturation=True` and `save_specific_discharge=True`. Without saturation,
the run stops with "Saturation not found in budget".

Always call `run_simulation(silent=True, report=True)` and print the tail of the
returned buffer on failure. Never hide it.

## Notes

### Analytical check commands

```bash
python skills_v2/gwt-builder/scripts/check_gwt.py WS --gwf flow --gwt trans --cmin 0 --cmax C_SOURCE
# 1D or near-1D continuous source (P6):
python skills_v2/gwt-builder/scripts/check_gwt.py WS --cmin 0 --cmax 1 --ogata X V ALPHA_L C0 [DIFFC]                             # CHD/WEL+SSM (flux inlet)
python skills_v2/gwt-builder/scripts/check_gwt.py WS --cmin 0 --cmax 1 --ogata X V ALPHA_L C0 [DIFFC] --inlet dirichlet --x0 X0   # CNC
```

The Dirichlet form is too steep near a flux inlet (chd_aux template: NRMSE 5.1-12.6 %
for x ≤ 6 m), so the inlet type must match the source.

### Sizing

v = K·i/θ. Choose the duration so the front reaches the point of interest
(e.g. ≈ 1.5 × x/v for a breakthrough). Choose Δx for P4 and nstp for a Courant number ≤ 1.

### P14 Keep DSP XT3D on in 2-D / 3-D models (no xt3d_off)

Step 2b (2026-10-29): the gwt / reactive / ist / iterate / buy / mvr templates of v2.6.2 set DSP xt3d_off=True; Haiku copied it into 2-D / 3-D plumes. HTR01 (2-layer, heterogeneous, oblique flow): TCE to the creek 14.36 vs 12.69 kg/yr (+13 %); HTR02: minimum interception rate 1.148 vs 0.972 L/s (+18 %); MTR05: NH4 5.159 vs 5.514 (-6.4 %). The reference rerun with xt3d_off=True reproduced each answer exactly (Agent-FloPy-bench/results/skill_gap/scratch). Toolkit-arm transport runs with XT3D off were wrong in 12 of 59 cases, with it on in 15 of 259. v2.7: the templates keep XT3D on; audit_defaults rule dsp-xt3d-off WARNs XT3D_OFF in a 2-D / 3-D model with ALH != ATH1.

